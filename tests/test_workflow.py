"""Offline regression tests for input preparation, prediction maps and scoring.

Run `python -m unittest discover -s tests -v` from the repository root.
The fixtures check example configurations, identifier alignment, image axes,
metric outputs and ranking rules without study data or model training.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, mock
import json
import os
import shutil
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd
from PIL import Image

from methods import TESLA_run as tesla
from pipeline.analysis import cli, insample as ranking, gene_effects, hvg
from pipeline.metrics import Xenium_eval, VisiumHD_eval, spatial_eval_common as metrics
from pipeline.preprocessing.prepare_inputs import prepare


class WorkflowTests(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.image = self.root / 'image.tiff'
        Image.new('RGB', (12, 9)).save(self.image)

    def package(self, genes='B\tA', loc='001\t4\t2'):
        counts, locations = self.root/'counts', self.root/'locations'
        counts.write_text(f'spot\t{genes}\n001\t1\t2\n002\t3\t4\n')
        locations.write_text(f'barcode\tx\ty\n002\t11\t8\n{loc}\n')
        meta = self.root/'features'
        meta.write_text('name\tid\nA\tx\nB\ty\n')
        output = self.root/'prepared'
        prepare(counts, locations, self.image, output, 1, 4, 'demo', features_path=meta)
        return output

    def test_example_configurations(self):
        root = Path(__file__).resolve().parents[1]
        configs = root / 'configs'
        for path in configs.glob('*.example.json'):
            with self.subTest(config=path.name):
                self.assertIsInstance(json.loads(path.read_text(encoding='utf-8')), dict)

        # Exercise the documented batch entry point without external inputs.
        example = configs / 'method_runs.example.json'
        result = subprocess.run(
            [sys.executable, 'run_methods.py', '--config', str(example), '--dry-run'],
            cwd=root, capture_output=True, text=True, check=True,
        )
        jobs = json.loads(result.stdout)
        expected = json.loads(example.read_text(encoding='utf-8'))['jobs']
        self.assertEqual([job['id'] for job in jobs], [job['id'] for job in expected])

    def test_label_and_barcode_round_trip(self):
        output = self.package()
        positions = tesla.read_positions(output/'spatial/tissue_positions_list_with_header.csv')
        with h5py.File(output/'filtered_feature_bc_matrix.h5') as handle:
            mat = handle['matrix']
            self.assertEqual(list(mat['features/id'].asstr()[:]), ['y', 'x'])
            self.assertEqual(list(mat['features/name'].asstr()[:]), ['B', 'A'])
            self.assertEqual(list(mat['data'][:]), [1, 2, 3, 4])
            index = pd.Index(mat['barcodes'].asstr()[:])
        self.assertEqual(list(index), ['001', '002'])
        ad = SimpleNamespace(obs_names=index, obs=pd.DataFrame(index=index))
        tesla.assign_spatial_coordinates(ad, positions.iloc[::-1], (9, 12))
        np.testing.assert_array_equal(ad.obs[['pixel_x','pixel_y']], [[2,4],[8,11]])

    def test_identifier_checks(self):
        with self.assertRaisesRegex(ValueError, 'unique'):
            self.package('A\tA')
        with self.assertRaisesRegex(ValueError, 'outside'):
            self.package(loc='001\t12\t2')
        with self.assertRaisesRegex(ValueError, 'ambiguous'):
            tesla.gene_index(['Gene', 'GENE'])
        ad = SimpleNamespace(obs=pd.DataFrame(dict(x=[5,10], y=[10,5])),
                             var_names=['GENE','GENE-1'], X=np.eye(2))
        with self.assertRaisesRegex(ValueError, 'ambiguous'):
            tesla.h5ad2pkl(ad, self.root, 5, ['Gene', 'GENE'], n_jobs=1)

    def test_reference_grid(self):
        grid = metrics.build_gt_hist
        np.testing.assert_array_equal(grid([[0,0],[8.9,11.9]],2,2,9,12), np.eye(2))
        with self.assertRaisesRegex(ValueError, '2 of 3'):
            grid([[-1,0],[0,12],[8,11]],2,2,9,12)

    def test_tesla_rectangular_export(self):
        # TESLA emits x along height and y along width, beginning at one patch.
        pred = SimpleNamespace(obs=pd.DataFrame(dict(x=[5, 10, 5], y=[15, 5, 10])),
                               var_names=['A', 'B'], X=np.array([[1, 4], [2, 5], [3, 6]]))
        tesla.h5ad2pkl(pred, self.root, 5, ['b', 'a'], n_jobs=1)
        output = self.root/'tesla_enhanced'
        np.testing.assert_array_equal(tesla.load_genes_by_name(output, 'a'), [[0,3,1],[2,0,0]])
        np.testing.assert_array_equal(tesla.load_genes_by_name(output, 'b'), [[0,6,4],[5,0,0]])

    def test_tesla_checks_image_axes(self):
        table = tesla.read_positions(self.package()/'spatial/tissue_positions_list_with_header.csv')
        ad = SimpleNamespace(obs_names=table.index, obs=pd.DataFrame(index=table.index))
        for column, invalid in [('pxl_row_in_fullres', 9), ('pxl_col_in_fullres', 12)]:
            with self.assertRaisesRegex(ValueError, column):
                tesla.assign_spatial_coordinates(ad, table.assign(**{column: invalid}), (9, 12, 3))

    def test_metric_outputs(self):
        sample = self.root/'rep1'
        (sample/'cnts-super').mkdir(parents=True)
        (sample/'gene-names.txt').write_text('G\n')
        metrics.dump_pkl_gz(np.arange(108).reshape(9,12), str(sample/'cnts-super/G.pkl.gz'))
        ref, out = self.root/'ref.tsv', self.root/'scores'
        argv = ['eval','--he-path',str(self.image),'--transcript-use-path',str(ref),
                '--algorithm','scstGCN','--prediction-path',str(sample),
                '--output-path',str(out)]
        ref.write_text('feature_name\tx\ty\nG\t4\t3\n')
        with mock.patch.object(sys, 'argv', argv):
            Xenium_eval.main()
            ref.write_text('feature_name\tx\ty\nG\t4\t3\nG\t5\t1\n')
            with self.assertRaises(FileExistsError):
                Xenium_eval.main()
        self.assertEqual(pd.read_csv(out/'rep1.csv').gt_counts.iat[0], 1)
        with mock.patch.object(sys, 'argv', argv + ['--force']):
            Xenium_eval.main()
        self.assertEqual(pd.read_csv(out/'rep1.csv').gt_counts.iat[0], 2)
        args = SimpleNamespace(name_map={sample: 'rep1'}, force=False)
        with self.assertRaises(FileExistsError):
            VisiumHD_eval.evaluate_one_head(sample,'main','cnts-super',out,self.root,None,None,{},args)

    def test_ties_and_missing(self):
        data = pd.DataFrame(dict(dataset='sample', method=cli.METHODS, gene='A',
                                 **{key: 1. for key in cli.METRICS}))
        data['SSIM'] = [3,4,6,5,2,1]
        data['PSNR'] = [4,3,6,5,2,1]
        for m, f in data.groupby('method'):
            f.to_csv(self.root/f'sample_{m}.csv', index=False)
        for order in [cli.METHODS, cli.METHODS[::-1]]:
            frame = ranking.build_rank_table(str(self.root),'sample',methods=order).set_index('method')
            self.assertEqual(frame.loc['TESLA','SArank'],3)
            self.assertEqual(frame.loc['XFuse','SArank'],4)
            self.assertTrue(frame.loc['XFuse','SA_tied'])
        f = ranking.merge_and_rank_strict(data, ties='average')
        self.assertEqual(f.SArank.tolist()[:2], [3.5,3.5])
        data.loc[0,'PCC'] = np.nan
        f = ranking.merge_and_rank_strict(data)
        self.assertTrue(pd.isna(f.PArank.iat[0]))
        self.assertEqual(f.n_PCC.iat[0],0)
        self.assertEqual(f.SArank.iat[0],4)
        data[cli.METRICS] = np.nan
        f = ranking.merge_and_rank_strict(data)
        self.assertTrue(f[['PArank','SArank']].isna().all().all())

    def test_missing_group(self):
        data = pd.DataFrame(dict(gene=['A','B'], hvg_status='HVG',
                                 **{key: [1.,2.] for key in cli.METRICS}))
        data.to_csv(self.root/'demo_iSTAR_classified.csv', index=False)
        cli.main(['hvg','--input-dir',str(self.root),'--dataset','demo',
                  '--methods','iSTAR','--output-dir',str(self.root)])
        self.assertTrue(pd.read_csv(self.root/'hvg_statistics.csv').P_value.isna().all())
        data.loc[1,'hvg_status'] = 'non-HVG'
        self.assertTrue(np.isfinite(hvg.compare_groups(data, 'PCC')[3]))

    def test_numeric_outputs(self):
        source = self.root/'inputs'
        source.mkdir()
        frame = pd.DataFrame(dict(dataset='demo', method='iSTAR', gene=['a', 'b'],
                                  Spatial_Variability_Level=['Low', 'High'],
                                  Gene_Expression_Level=['Low', 'High'], gt_counts=[3, 5],
                                  **{key: [1., 2.] for key in cli.METRICS}))
        def run(task, *args):
            cli.main([task, *map(str, args), '--output-dir', str(self.root)])
        def result(name):
            return pd.read_csv(self.root/(name+'.csv'))
        frame.to_csv(source/'demo_iSTAR_classified.csv', index=False)
        run('strata','--input-dir',source,'--dataset','demo','--methods','iSTAR')
        self.assertEqual(result('strata_statistics').n_genes.sum(), 12)
        run('gene-effects','--input-dir',source)
        self.assertEqual(set(result('gene_property_effects').task), {'Prediction','Structure'})
        self.assertTrue(np.isnan(gene_effects.zscore(pd.Series([np.nan, np.nan]))).all())
        adj = source/'iSTAR'
        adj.mkdir()
        frame.to_csv(adj/'within_slice.csv', index=False)
        frame.iloc[::-1].assign(**{k: [3., 2.] for k in cli.METRICS}).to_csv(adj/'cross_slice.csv', index=False)
        run('adjacent','--input-dir',source,'--methods','iSTAR')
        self.assertTrue((result('adjacent_statistics').n_pairs == 2).all())
        scheme = source/'rep1/fixed_spotSize'
        scheme.mkdir(parents=True)
        frame.to_csv(scheme/'spotDistance_100.csv', index=False)
        run('resolution','--input-dir',source,'--dataset','demo','--method','TESLA')
        self.assertEqual(len(result('res_rank')), 2)
        config = self.root/'fov.json'
        config.write_text(json.dumps({'fov_dirs': {'500': 'regions'}}))
        regions = self.root/'regions'
        regions.mkdir()
        frame.to_csv(regions/'minx0_maxx500_miny0_maxy500.csv', index=False)
        run('fov','--config',config)
        self.assertIn('PARnorm_all_fov',result('fov_gene_metrics').columns)
        raw = self.root/'usability.csv'
        raw.write_text('method,Input,Scale,Analysis\niSTAR,1,0,0.5\n')
        run('usability','--input',raw)
        self.assertEqual(result('normalized_usability').Analysis.iat[0], 0.5)
        self.assertEqual(list(self.root.rglob('*.pdf')), [])

    def test_istar_pixel_size(self):
        # Stop at the first rescale call, before feature extraction or training.
        methods = Path(__file__).resolve().parents[1]/'methods'
        shutil.copyfile(methods/'patches/iSTAR/impute.py', self.root/'impute.py')
        (self.root/'rescale.py').write_text('raise SystemExit(42)\n')
        for value in [None, '0.75', '0', '-1', 'NaN', 'inf', 'invalid']:
            with self.subTest(value=value):
                work = self.root/str(value)
                work.mkdir()
                env = dict(os.environ, SRBENCH_PYTHON=sys.executable)
                env.pop('ISTAR_PIXEL_SIZE', None)
                env.pop('PID_FILE', None)
                if value is not None:
                    env['ISTAR_PIXEL_SIZE'] = value
                run = subprocess.run(['bash', methods/'iSTAR_run.sh', work],
                                     cwd=self.root, env=env, capture_output=True, text=True)
                target = work/'pixel-size.txt'
                if value in [None, '0.75']:
                    self.assertEqual(run.returncode, 42, run.stderr)
                    self.assertEqual(target.read_text().strip(), value or '0.5')
                else:
                    self.assertIn('ISTAR_PIXEL_SIZE', run.stderr)
                    self.assertFalse(target.exists())

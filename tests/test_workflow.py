"""Offline regression tests using small synthetic inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, mock
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from methods import TESLA_run as tesla
from pipeline.analysis import cli, fig2_insample as ranking, fig2_spatial, fig3_hvg
from pipeline.analysis import fig3_summary, fig4_adjacent
from pipeline.metrics import Xenium_eval, VisiumHD_eval, spatial_eval_common as metrics
from pipeline.preprocessing.prepare_inputs import prepare


class WorkflowTests(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.addCleanup(plt.close, 'all')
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
        for grid in (metrics.build_gt_hist, fig2_spatial.build_gt_hist_by_he_grid,
                     fig4_adjacent.build_gt_hist_by_he_grid):
            np.testing.assert_array_equal(grid([[0,0],[8.9,11.9]],2,2,9,12), np.eye(2))
            with self.assertRaisesRegex(ValueError, '2 of 3'):
                grid([[-1,0],[0,12],[8,11]],2,2,9,12)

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
            frame = ranking.build_df_for_plot(str(self.root),'sample',methods=order).set_index('method')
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
        labels = []
        def capture(*args, **kwargs):
            labels.extend(t.get_text() for ax in plt.gcf().axes for t in ax.texts)
        with mock.patch.object(plt, 'savefig', capture):
            cli.main(['hvg','--input-dir',str(self.root),'--dataset','demo',
                      '--methods','iSTAR','--output-dir',str(self.root)])
        self.assertEqual(labels, ['NA']*6)
        self.assertTrue(pd.read_csv(self.root/'hvg_statistics.csv').P_value.isna().all())
        data.loc[1,'hvg_status'] = 'non-HVG'
        self.assertTrue(np.isfinite(fig3_hvg.compare_groups(data, 'PCC')[3]))

    def test_threshold_and_quartiles(self):
        _, ax, _ = fig2_spatial.plt_qq(np.arange(6),np.arange(6),'demo',inner=.3)
        self.assertEqual(sum('30%' in t.get_text() for t in ax.get_legend().texts), 3)
        x = [1,1,1,1,1,4]
        frame = pd.DataFrame(dict(method='iSTAR', Delta_gene_expression_level=x,
                                  Delta_spatial_variability=x))
        _, ax = plt.subplots()
        fig3_summary.scatter_with_method_mean_and_iqr(ax,frame,['iSTAR'])
        self.assertEqual(ax.lines[0].get_xdata()[0],1.5)
        self.assertTrue(np.isnan(fig3_summary.zscore(pd.Series([np.nan, np.nan]))).all())

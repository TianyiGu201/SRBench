"""Run the external SuperST implementation and export both original outputs."""
import argparse
import gzip
import os
from pathlib import Path
import pickle
import sys
import numpy as np

def find_nonzero_bounds(image):
    rows, cols = np.where(image != 0)
    if rows.size == 0 or cols.size == 0:
        return None
    min_row = rows.min()
    max_row = rows.max() + 1
    min_col = cols.min()
    max_col = cols.max() + 1
    return min_row, max_row, min_col, max_col

def crop_maps(predictions, output_shape):
    """Use a fixed rectangle for all genes of an output head."""
    if not len(predictions):
        raise ValueError("No SuperST predictions")
    if any(x.ndim != 2 or x.shape != predictions[0].shape for x in predictions):
        raise ValueError("Expected one common 2D grid per SuperST output head")
    if output_shape is not None:
        height, width = output_shape
        rows, cols = predictions[0].shape
        if not (0 < height <= rows and 0 < width <= cols):
            raise ValueError("Invalid unpadded output extent")
        return [x[:height, :width] for x in predictions]
    bounds = {find_nonzero_bounds(x) for x in predictions}
    bounds.discard(None)
    if len(bounds) != 1:
        raise ValueError("Supply --output-shape for an ambiguous padding extent")
    top, bottom, left, right = bounds.pop()
    return [x[top:bottom, left:right] for x in predictions]


def store_results(predictions, gene_names, output_path):
    if len(predictions) != len(gene_names):
        raise ValueError("Prediction and feature counts differ")
    for gene_idx in range(len(gene_names)):
        gene_data = predictions[gene_idx]
        with gzip.open(output_path+"/"+gene_names[gene_idx]+".pkl.gz", "wb", compresslevel=9) as f:
            pickle.dump(gene_data, f)

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work_dir', type=Path)
    parser.add_argument('target_s', type=int, help='Dataset-specific target size')
    parser.add_argument('--output-shape', type=int, nargs=2, metavar=('HEIGHT', 'WIDTH'),
                        help='Extent of the unpadded image on the output grid')
    parser.add_argument('--method-dir', type=Path, default=Path.cwd())
    args = parser.parse_args(argv)
    sys.path.insert(0, str(args.method_dir.resolve()))
    from app import merge
    import h5py
    prefix = str(args.work_dir.resolve())
    target_s = args.target_s
    if target_s <= 0:
        parser.error('target_s must be positive')
    tissue_dir = prefix
    with h5py.File(f"{prefix}/filtered_feature_bc_matrix.h5","r") as f:
        Tgenes = list(f['matrix']['features']['name'][:])
    Tgenes = [g.decode('utf-8') if isinstance(g, bytes) else g for g in Tgenes]


    if len(set(Tgenes)) != len(Tgenes):
        raise ValueError("Feature names must be unique")
    demask_image_t, demask_image_t_g, tsimg1_, conv_spatial_images_ = \
        merge(tissue_dir, Tgenes, target_s= target_s, num_iter = 320, is_cut_bg = True)

    demask_image_t = crop_maps(demask_image_t, args.output_shape)
    demask_image_t_g = crop_maps(demask_image_t_g, args.output_shape)

    output_t_dir = f"{prefix}/SuperST_enhanced_t/"
    output_t_g_dir = f"{prefix}/SuperST_enhanced_t_g/"
    os.makedirs(output_t_dir, exist_ok = True)
    os.makedirs(output_t_g_dir, exist_ok = True)

    store_results(demask_image_t, Tgenes, output_t_dir)
    store_results(demask_image_t_g, Tgenes, output_t_g_dir)

if __name__ == '__main__':
    main()

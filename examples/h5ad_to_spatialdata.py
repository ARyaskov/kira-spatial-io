"""Convert kira-spatial-io's H5AD to a SpatialData Zarr store."""

import argparse
import json
import math
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from spatialdata import SpatialData
from spatialdata.models import Image2DModel, PointsModel, TableModel
from spatialdata.transformations import Identity, Scale


def registered_image(path: Path, scale: float):
    from imageio.v3 import imread

    image = imread(path)
    if image.ndim == 2:
        image = image[np.newaxis, ...]
    elif image.ndim == 3 and image.shape[2] in (1, 3, 4):
        image = np.moveaxis(image, 2, 0)
    else:
        raise ValueError("Expected a grayscale, RGB or RGBA histology image.")
    transform = Scale([1 / scale, 1 / scale], axes=("x", "y"))
    return Image2DModel.parse(
        image,
        dims=("c", "y", "x"),
        transformations={"full-resolution-pixel": transform},
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--image", type=Path, help="Optional registered histology image.")
    parser.add_argument("--image-resolution", choices=("fullres", "hires", "lowres"))
    parser.add_argument("--scalefactors", type=Path, help="Space Ranger scalefactors_json.json.")
    args = parser.parse_args()
    if args.image is None and (args.image_resolution or args.scalefactors):
        parser.error("Image resolution and scale factors require --image.")
    resolution = args.image_resolution or "fullres"
    scale = 1.0
    if resolution != "fullres":
        if args.scalefactors is None:
            parser.error("Downsampled images require --scalefactors.")
        try:
            scales = json.loads(args.scalefactors.read_text(encoding="utf-8"))
            scale = float(scales[f"tissue_{resolution}_scalef"])
        except (OSError, KeyError, TypeError, ValueError) as error:
            parser.error(f"Invalid scale factors: {error}")
        if not math.isfinite(scale) or scale <= 0.0:
            parser.error("The selected image scale must be finite and positive.")
    elif args.scalefactors is not None:
        parser.error("--scalefactors applies to hires or lowres images.")

    matrix = ad.read_h5ad(args.input)
    coordinate_system = matrix.uns["kira_coordinate_system"]
    coordinates = pd.DataFrame(
        matrix.obsm["spatial"],
        index=matrix.obs_names,
        columns=["x", "y"],
    )
    region = "observations"
    # Keep the point index and the table's instance identifier identical.
    points = PointsModel.parse(
        coordinates.sort_index(),
        coordinates={"x": "x", "y": "y"},
        transformations={coordinate_system: Identity()},
    )
    matrix.obs["region"] = pd.Categorical([region] * matrix.n_obs)
    matrix.obs["instance_id"] = matrix.obs_names.to_numpy()
    table = TableModel.parse(
        matrix, region=region, region_key="region", instance_key="instance_id"
    )
    images = {}
    if args.image is not None:
        if coordinate_system != "full-resolution-pixel":
            parser.error("Registering histology requires coordinates in full-resolution pixels.")
        images["histology"] = registered_image(args.image, scale)
    SpatialData(points={region: points}, tables={"counts": table}, images=images).write(args.output)


if __name__ == "__main__":
    main()

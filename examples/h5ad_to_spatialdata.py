"""Convert kira-spatial-io's H5AD to a SpatialData Zarr store."""

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd
from spatialdata import SpatialData
from spatialdata.models import PointsModel, TableModel
from spatialdata.transformations import Identity


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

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
        coordinates,
        coordinates={"x": "x", "y": "y"},
        transformations={coordinate_system: Identity()},
    )
    matrix.obs["region"] = pd.Categorical([region] * matrix.n_obs)
    matrix.obs["instance_id"] = matrix.obs_names.to_numpy()
    table = TableModel.parse(
        matrix, region=region, region_key="region", instance_key="instance_id"
    )
    SpatialData(points={region: points}, tables={"counts": table}).write(args.output)


if __name__ == "__main__":
    main()

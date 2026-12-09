
from pathlib import Path
import numpy as np
import geopandas as gpd
import rasterio
from rasterio.windows import Window
from rasterstats import zonal_stats
import pandas as pd


# --------------------------------------------------
# Directories
# --------------------------------------------------

base_dir = Path(
    "/mnt/HDD7/juliae/WBGT-heat-project/conus"
)

nlcd_dir = base_dir / "NLCD"

grid_file = (
    base_dir /
    "CONUS_grid" /
    "ERA5Land_0pnt1_grid.shp"
)

output_dir = base_dir / "urban"
output_dir.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# Settings
# --------------------------------------------------

years = range(2000, 2026)

urban_classes = [22, 23, 24]

urban_threshold = 0.33

# Assign a unique identifier to every grid cell.
grid = gpd.read_file(grid_file)

grid = grid.reset_index(drop=True)
grid["grid_id"] = np.arange(len(grid))


# --------------------------------------------------
# Function: Create binary urban mask
# --------------------------------------------------

def create_urban_mask(nlcd_file, mask_file):

    with rasterio.open(nlcd_file) as src:

        profile = src.profile.copy()

        profile.update(
            dtype="uint8",
            count=1,
            nodata=255,
            compress="DEFLATE"
        )

        with rasterio.open(
            mask_file, "w", **profile
        ) as dst:

            # Process raster block by block
            for _, window in src.block_windows(1):

                data = src.read(1, window=window)

                # Identify valid NLCD pixels
                valid = src.read_masks(
                    1, window=window
                ) > 0

                # Urban = 1, rural = 0
                urban = np.zeros(
                    data.shape, dtype=np.uint8
                )

                urban[np.isin(
                    data, urban_classes
                )] = 1

                # Preserve original NoData pixels
                urban[~valid] = 255

                dst.write(
                    urban, 1, window=window
                )


# --------------------------------------------------
# Function: Process one year
# --------------------------------------------------

def process_year(year):

    print(f"\nProcessing {year}...")

    # Locate annual NLCD raster
    version = "1" if year <= 2024 else "2"
    
    year_folder = nlcd_dir / (
        f"Annual_NLCD_LndCov_{year}_CU_C1V{version}"
    )

    if not year_folder.exists():
        raise FileNotFoundError(
            f"Missing NLCD folder: {year_folder}"
        )

    tif_files = list(year_folder.rglob("*.tif"))

    if len(tif_files) != 1:
        raise ValueError(
            f"Expected one TIFF in {year_folder}, "
            f"found {len(tif_files)}"
        )

    nlcd_file = tif_files[0]

    # Temporary binary raster
    mask_file = output_dir / f"urban_mask_{year}.tif"

    # Create urban/rural mask
    create_urban_mask(nlcd_file, mask_file)

    # Match grid CRS to NLCD raster CRS
    with rasterio.open(mask_file) as src:

        grid_projected = grid.to_crs(src.crs)

    # --------------------------------------------------
    # Calculate mean urban fraction per grid cell
    # --------------------------------------------------

    stats = zonal_stats(
        grid_projected.geometry,
        str(mask_file),
        stats=["mean"],
        all_touched=False,
        nodata=255
    )

    # Mean of binary raster = urban fraction
    urban_fraction = pd.Series(
        [item["mean"] for item in stats],
        dtype="float64"
    )

    # Apply the QGIS threshold
    urban = pd.Series(
        pd.NA, index=urban_fraction.index,
        dtype="Int64"
    )

    valid = urban_fraction.notna()

    urban.loc[valid] = (
        urban_fraction.loc[valid] > urban_threshold
    ).astype(int)

    # --------------------------------------------------
    # Save results
    # --------------------------------------------------

    result = grid.copy()

    result["urban_fraction"] = urban_fraction.values
    result["urban"] = urban.values
    result["year"] = year

    output_file = (
        output_dir / f"urban_{year}.gpkg"
    )

    result.to_file(
        output_file,
        driver="GPKG"
    )

    # Remove temporary raster
    mask_file.unlink()

    print(f"Saved: {output_file}")
    print(
        "Urban cells:",
        (result["urban"] == 1).sum()
    )
    print(
        "Rural cells:",
        (result["urban"] == 0).sum()
    )
    print(
        "Missing cells:",
        result["urban"].isna().sum()
    )


# --------------------------------------------------
# Run all years
# --------------------------------------------------

for year in years:

    try:
        process_year(year)

    except Exception as e:
        print(f"ERROR processing {year}: {e}")

print("\nFinished processing all years.")

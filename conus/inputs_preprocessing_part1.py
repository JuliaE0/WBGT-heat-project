# ---- Variable preprocessing 2000 to 2025 ----

# Preprocess these WBGT input variables: ssrd_W, fdir_frac, pres, Tair, relhum, speed, urban
# other WBGT inputs: cza, fdir, and solarRet will be derived in R

# install required libraries
# !pip install xarray netCDF4 h5netcdf numpy rioxarray regionmask geopandas rasterio

import xarray as xr
import numpy as np
import geopandas as gpd
import regionmask
from pathlib import Path


INPUT_DIR_ERA5_LAND = Path("era5_land_data")
INPUT_DIR_ERA5 = Path("era5_interpolated")
OUTPUT_DIR = Path("wbgt_inputs_part1")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

def preprocess_variables(era5_land, era5, year):
    """
    preprocess input variables
    """

    # convert t2m from K to Celsius -- used as "Tair" input
    Tair = era5_land["t2m"] - 273.15
    Tair.attrs["units"] = "C"

    # convert d2m from K to Celsius -- used in "relhum" calculation
    d2m_c = era5_land["d2m"] - 273.15
    d2m_c.attrs["units"] = "C"

    # convert sp from Pa to hPa -- used as "pres" input
    pres = era5_land["sp"] / 100
    pres.attrs["units"] = "hPa"
    
    # calculate relative humidity (%) -- used as "relhum" input
    vapor_pres = 610.94*np.exp(17.625*d2m_c / (243.04+d2m_c))
    sat_vapor_pres = 610.94*np.exp(17.625*Tair / (243.04+Tair))
    relhum = 100*(vapor_pres/sat_vapor_pres)
    relhum.attrs["long_name"] = "relative humidity (%)"
    relhum.attrs["units"] = "%"

    # calculate wind speed (m/s) -- used as "speed" input
    u = era5_land["u10"]
    v = era5_land["v10"]
    speed = np.sqrt(u**2 + v**2)
    speed.attrs["long_name"] = "wind speed (m/s)"
    speed.attrs["units"] = "m s**-1"

    # convert ERA5 fdir from J/m2 to W/m2 -- used in fdir_frac
    fdir_W = era5["fdir"] / 3600       # divide by 3600 seconds since hourly accumulated
    fdir_W.attrs["long_name"] = "Total sky direct solar radiation at surface"
    fdir_W.attrs["units"] = "W m**-2"

    # convert ERA5 ssrd from J/m2 to W/m2 -- used in fdir_frac
    ssrd_W = era5["ssrd"] / 3600       # divide by 3600 seconds since hourly accumulated
    ssrd_W.attrs["long_name"] = "Surface solar radiation downwards"
    ssrd_W.attrs["units"] = "W m**-2"

    # calculate fdir_frac -- used to calculate cza, fdir, solarRet
    fdir_frac = xr.where(ssrd_W.isnull(), np.nan, 
                xr.where(ssrd_W > 0, fdir_W.values / ssrd_W.where(ssrd_W > 0), 0.0))
    fdir_frac.attrs["long_name"] = "fraction of surface solar radiation that is direct (0-1)"
    fdir_frac.attrs["units"] = ""  # no units since it's a fraction

    # load urban variable -- used as "urban" input
    URBAN_DIR = Path("urban")
    urban_file = URBAN_DIR / f"urban_{year}.gpkg"

    # Read urban GeoPackage
    urban_gdf = gpd.read_file(urban_file)

    # Reproject to ERA5-Land CRS (WGS84)
    urban_gdf = urban_gdf.to_crs("EPSG:4326")

    # Remove missing urban values and invalid geometries
    urban_gdf = urban_gdf.dropna(subset=["urban"])
    urban_gdf = urban_gdf[
        urban_gdf.geometry.notna() &
        ~urban_gdf.geometry.is_empty
    ]

    # Keep only valid urban classifications (0 or 1)
    urban_gdf = urban_gdf[urban_gdf["urban"].isin([0, 1])]

    # Create ERA5-Land spatial grid
    from rasterio.features import rasterize
    from rasterio.transform import from_origin

    latitude = era5_land.latitude.values
    longitude = era5_land.longitude.values

    # Determine grid resolution
    lat_res = abs(latitude[1] - latitude[0])
    lon_res = abs(longitude[1] - longitude[0])

    # Create raster transform
    transform = from_origin(
        longitude.min() - lon_res / 2,
        latitude.max() + lat_res / 2,
        lon_res,
        lat_res
    )

    # Rasterize urban polygons
    urban_array = rasterize(
        (
            (geom, int(value))
            for geom, value in zip(
                urban_gdf.geometry,
                urban_gdf["urban"]
            )
        ),
        out_shape=(len(latitude), len(longitude)),
        transform=transform,
        fill=0,
        dtype="uint8"
    ).astype("int8")

    # Create xarray DataArray
    urban = xr.DataArray(
        urban_array,
        dims=("latitude", "longitude"),
        coords={
            "latitude": latitude,
            "longitude": longitude
        },
        name="urban"
    )

    # Expand across all hourly timestamps
    urban = urban.expand_dims(
        valid_time=era5_land.valid_time
    )

    urban.attrs["long_name"] = "urban (1), rural (0)"
    urban.attrs["units"] = ""

    # create placeholder variables for v_cza, v_fdir, and v_solarRet to be calculated in R
    shape = ssrd_W.shape  # (time, lat, lon)
    v_cza = xr.DataArray(
        np.full(shape, np.nan, dtype="float32"),
        dims=ssrd_W.dims,
        coords=ssrd_W.coords,
        name="v_cza")
    v_fdir = xr.DataArray(
        np.full(shape, np.nan, dtype="float32"),
        dims=ssrd_W.dims,
        coords=ssrd_W.coords,
        name="v_fdir")
    v_solarRet = xr.DataArray(
        np.full(shape, np.nan, dtype="float32"),
        dims=ssrd_W.dims,
        coords=ssrd_W.coords,
        name="v_solarRet"    )

    ########### set consistent coordinates
    latitude = Tair.latitude.values
    longitude = Tair.longitude.values
    
    ssrd_W = ssrd_W.assign_coords(latitude=latitude, longitude=longitude)
    pres = pres.assign_coords(latitude=latitude, longitude=longitude)
    fdir_frac = fdir_frac.assign_coords(latitude=latitude, longitude=longitude)
    relhum = relhum.assign_coords(latitude=latitude, longitude=longitude)
    speed = speed.assign_coords(latitude=latitude, longitude=longitude)
    
    ########### build working dataset: save preprocessed variables into a dataset
    preprocessed = xr.Dataset(
        {"ssrd_W": ssrd_W,
         "fdir_frac": fdir_frac,
         "pres": pres,
         "Tair": Tair,
         "relhum": relhum,
         "speed": speed,
         "urban": urban,
         "v_cza": v_cza,
         "v_fdir": v_fdir,
         "v_solarRet": v_solarRet
        },
    coords={
        "valid_time": Tair.valid_time,
        "latitude": Tair.latitude.values,
        "longitude": Tair.longitude.values,
        }
        )
    preprocessed = preprocessed.sortby("latitude", ascending=False)
    
    # Create needed coordinates
    time = preprocessed.valid_time
    preprocessed = preprocessed.assign_coords(
        year = time.dt.year,
        month = time.dt.month,
        day=time.dt.day,
        hour=time.dt.hour,
        # decimal day of month (UTC)
        dday = (time.dt.day
                + time.dt.hour / 24
                + time.dt.minute / 1440
                + time.dt.second / 86400))
    
    return preprocessed



def main():
    files = sorted(INPUT_DIR_ERA5_LAND.glob("era5_land_*.nc"))

    for file in files:
        year = file.stem.split("_")[2]
        month = file.stem.split("_")[3]
        
        output_file = OUTPUT_DIR/f"wbgt_inputs_{year}_{month}.nc"
        
        if output_file.exists():
            print(f"Skipping existing: {output_file.name}")
            continue
        
        nn_file = INPUT_DIR_ERA5 / f"era5_{year}_{month}_nn.nc"

        print(f"Processing: {year}-{month}")

        with xr.open_dataset(file) as era5_land, xr.open_dataset(nn_file) as era5:
            ds = preprocess_variables(era5_land, era5, year)
            ds.to_netcdf(output_file)

    print("Done.")


if __name__ == "__main__":
    main()




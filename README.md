# <img src="images/obistherm-logo.jpg" width="160px" align="right" /> `obistherm` - OBIS occurrence data matched with monthly sea temperature

<!-- [![DOI](https://zenodo.org/badge/841961835.svg)](https://doi.org/10.5281/zenodo.18024478) -->
[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.18024478-blue)](https://doi.org/10.5281/zenodo.18024478)
[![Products catalogue](https://raw.githubusercontent.com/iobis/badges/refs/heads/main/badges/obis-products_catalogue.svg)](https://products.obis.org/dataset/10-5281-zenodo-18024478)
[![IOC](https://raw.githubusercontent.com/iobis/badges/refs/heads/main/badges/ioc-hlo3_resilience_to_climate_change.svg)](https://www.ioc.unesco.org/en/mission-and-objectives)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/iobis/obistherm)

`obistherm` is a dataset that links marine species occurrence records from OBIS with seawater temperature data from four satellite products: GLORYS, CoralTemp, MUR, and OSTIA. Each occurrence record is matched to the corresponding temperature value at its location and date (at monthly resolution), across multiple depth layers and, where available, at the recorded depth. See how to download the dataset [here](https://github.com/iobis/obistherm#accessing-the-dataset) and how to use it [here](https://github.com/iobis/obistherm#using-the-data). You can also explore examples on the [product page](https://iobis.github.io/obistherm/). Instructions on how to cite the dataset are available [here](https://github.com/iobis/obistherm#data-license-and-citation).

The dataset structure is described in [this document](https://github.com/iobis/obistherm/blob/main/structure.md). Check the [release notes](https://github.com/iobis/obistherm/blob/main/RELEASE.md) for more information about the current version.

> [!IMPORTANT]
> The current version of `obistherm` is based on the June 2026 data export and will be updated monthly following the publication of the paper describing it, which happened in November 2026. **However, due to changes in NOAA's offer of some datasets, we are postponing the launch of the new version to January 2027.**

## Temperature sources

At this moment, the dataset include temperature information from four sources:

- [Global Ocean Physics Reanalysis (CMEMS - GLORYS)](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description) - The GLORYS product is the CMEMS global ocean eddy-resolving reanalysis (1993 onward). It is based on the current real-time global forecasting CMEMS system. The model component is the NEMO platform. This is a modeled product, with 50 vertical levels and offered at a 1/12° resolution (equirectangular grid). This is a L4 product.
- [Daily Global 5km Satellite Sea Surface Temperature (NOAA - CoralTemp)](https://coralreefwatch.noaa.gov/product/5km/index_5km_sst.php) - The NOAA Coral Reef Watch (CRW) daily global 5km Sea Surface Temperature (SST) product (CoralTemp), shows the nighttime ocean temperature measured at the surface (1986 onward). The product was developed from two related reanalysis (i.e. reprocessed) SST products and a near real-time SST product.
- [Multi-Scale Ultra High Resolution Sea Surface Temperature (NASA - MUR-SST)](https://podaac.jpl.nasa.gov/dataset/MUR-JPL-L4-GLOB-v4.1) - MUR provides global SST data every day at a spatial resolution of 0.01 degrees in longitude-latitude coordinates, roughly at 1 km intervals (2002 onward). The MUR dataset is among the highest resolution SST analysis datasets currently available.
- [Global Ocean OSTIA Sea Surface Temperature and Sea Ice Analysis](https://data.marine.copernicus.eu/product/SST_GLO_SST_L4_REP_OBSERVATIONS_010_011/description) - The OSTIA global foundation Sea Surface Temperature product provides daily gap-free maps of Foundation Sea Surface Temperature at 0.05° grid resolution, using in-situ and satellite data from both infrared and microwave radiometers (2007 onward). The OSTIA system is run by the UK's Met Office and delivered by IFREMER PU. This is a L4 product. Recent data comes from the NRT (Near Real Time) version of the product, while older data comes from the Reprocessed version (see column `ostiaProduct`).

## Data license and citation

The OBIS dataset is built from source datasets that are licensed with CC0, CC BY, or CC BY-NC licenses. License and citation information for every source dataset is available at s3://obis-open-data/licenses.tsv. Although most of the underlying data are licensed with open CC0 and CC BY licenses, the full OBIS dataset is licensed under CC BY-NC and can be cited as follows:

Ocean Biodiversity Information System (OBIS) (25 March 2025) OBIS Occurrence Data. Intergovernmental Oceanographic Commission of UNESCO. https://doi.org/10.25607/obis.occurrence.b89117cd.


## Codes

The production of this dataset is simple and depends on a single code: `get_temperatures.R` (and associated functions). An overview of the production steps is available [here](https://github.com/iobis/obistherm/blob/main/pseudocode.md). Before starting, ensure that all requirements are met (run `setup.R`).

Once the data is downloaded, the separate `parquet` files are aggregated, the H3 index is added, and the file is converted to GeoParquet. This is done through the `aggregate_files.R`

For downloading data from Copernicus you will need a valid account (you can create one for free [here](https://data.marine.copernicus.eu/register)). You should then store your credentials on the environment using the following:

``` r
usethis::edit_r_environ()
```

And then add:

``` r
COPERNICUS_USER="your user"
COPERNICUS_PWD="your password"
```

Alternatively, you can supply the credentials directly in the code.

## Accessing the dataset

The final dataset is available through the OBIS AWS S3 bucket `s3://obis-products/obistherm`. If you have the **AWS** CLI program installed in your computer, you can run the following in the command line:

``` bash
aws s3 cp --recursive s3://obis-products/obistherm . --no-sign-request
```
What will download all files to your local folder. Alternatively, on R you can use the `aws.s3` package:

``` r
library(aws.s3)

local_folder <- "obistherm"
fs::dir_create(local_folder)

bucket <- "obis-products"
s3_folder <- "obistherm"
s3_objects <- get_bucket(bucket = bucket, prefix = s3_folder, use_https = TRUE, max = Inf)

i <- 0
total <- length(s3_objects)
for (obj in s3_objects) {
    i <- i + 1
    cat("Downloading", i, "out of", total, "\n")
    s3_key <- obj$Key
    local_file <- file.path(local_folder, s3_key)

    if (!endsWith(s3_key, "/")) {
        save_object(
            object = s3_key,
            bucket = bucket,
            file = local_file,
            region = "",
            use_https = TRUE 
        )
        message(paste("Downloaded:", s3_key, "to", local_file))
    }
}
```

## Using the data

The data is stored as a [GeoParquet](https://geoparquet.org/) file. You can read it using [`arrow`](https://arrow.apache.org/), or with geospatial libraries (e.g. Python `GeoPandas`, R `sfarrow`). Although you can access it directly through the S3 bucket, it is always faster when you have a local copy stored.

We also recommend using DuckDB for fast querying of the Parquet files. You can learn more about using DuckDB with OBIS Parquet datasets [here](https://resources.obis.org/tutorials/duckdb-part1/).

Accessing through `arrow` (no spatial):

``` r
library(arrow)
library(dplyr)

ds <- open_dataset("obistherm") # path to the dataset

acanthuridae <- ds |>
    filter(family == "Acanthuridae") |>
    filter(!absence) |>
    collect()

head(acanthuridae)
```

> [!TIP]
> As you noticed, we added `filter(!absence)` to our `dplyr` query. This is because `obistherm` **includes absences**. The absence flag is a boolean (`TRUE` if type absence) in the field `absence`. If you are interested in keeping the absences just remove this filter, or if you need only the absences remove the `!` symbol.

With `sfarrow` (spatial, returns an `sf` object):

``` r
library(arrow)
library(dplyr)
library(sfarrow)

ds <- open_dataset("obistherm") # path to the dataset

acanthuridae <- ds |>
    filter(family == "Acanthuridae") |>
    filter(!absence)

acanthuridae <- read_sf_dataset(acanthuridae)

acanthuridae
```

You can also use the function `retrieve_data` which is [provided in this repo.](https://github.com/iobis/obistherm/blob/main/functions/retrieve_data.R) It will use DuckDB for fast querying.

``` r
source("https://raw.githubusercontent.com/iobis/obistherm/refs/heads/main/functions/retrieve_data.R")

# If you don't pass any value to datasource, it will use the S3 access point
# By default it returns only presences (not absences)
lthay <- retrieve_data(scientificname = "Leptuca thayeri", year = 2020)

# With a local source
lthay <- retrieve_data(scientificname = "Leptuca thayeri", year = 2020,
                       datasource = "obistherm")

# Use return_query = T to return only the DBI/DuckDB query, that you can use to access the data
lthay <- retrieve_data(scientificname = "Leptuca thayeri", year = 2020,
                       return_query = T)
```

Or directly through DuckDB:

``` r
# Example using duckDB with the S3 access point:
query <- "
select *
  from read_parquet('s3://obis-products/obistherm/*/*')
  where year = 2020 and species = 'Leptuca thayeri' and absence is not true;
"

con <- dbConnect(duckdb())
dbSendQuery(con, "install httpfs; load httpfs;")
result <- dbGetQuery(con, query)
dbDisconnect(con)

head(result)
```

On Python, you can use GeoPandas:

``` python
import geopandas as gpd
import pyarrow.dataset as ds

dataset = ds.dataset("/Volumes/OBIS2/results_final/", format="parquet", partitioning="hive")
cols = ["geometry", "species", "coraltempSST", "year"]
table = dataset.to_table(
    filter=(ds.field("species") == "Acanthurus chirurgus") &
           (ds.field("year") == 2000) &
           ~ds.field("absence"),
    columns=cols
)
gdf = gpd.GeoDataFrame.from_arrow(table)

gdf
```


## Examples

> [!NOTE]
> On all examples, we use a local copy stored in a folder called "obistherm". Change it to your local folder or access through the S3 access point.

### R

Temperature data for two fiddler crab species (family Ocypodidae):

``` r
source("https://raw.githubusercontent.com/iobis/obistherm/refs/heads/main/functions/retrieve_data.R")
library(ggplot2)

# Retrieves only presences:
ocy <- retrieve_data(scientificname = c(
    "Leptuca thayeri", "Minuca rapax"
), datasource = "obistherm/") # Change here with your data source or NULL
# to use the S3 access point

ocy_proc <- ocy |>
    mutate(date = as.Date(paste(year, month, "01", sep = "-"))) |>
    rename(glorysSST = surfaceTemperature) |>
    tidyr::pivot_longer(cols = ends_with("SST"),
                        names_to = "SSTsource", values_to = "sst")

ggplot(ocy_proc) +
    geom_point(aes(x = date, y = sst, color = SSTsource), alpha = .5) +
    geom_smooth(aes(x = date, y = sst, group = SSTsource),
                method = "lm", color = "grey30") +
    scale_color_manual(values = c("#11b5ae", "#4046ca", "#f68512", "#de3c82")) +
    xlab(NULL) + ylab("Temperature (°C)") +
    theme_light() +
    theme(
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        legend.position = "none",
        strip.text.x = element_text(face = "italic")
    ) +
    facet_grid(SSTsource ~ species)
```
![](images/fiddlers.png)


Spatial plots can be done very easily, as the dataset is in GeoParquet format.

``` r
library(arrow)
library(dplyr)
library(ggplot2)
library(sf)

ds <- open_dataset("aggregated")

acanthurus <- ds |>
    filter(!absence) |>
    select(species, coraltempSST, geometry, h3_7, year, month) |>
    filter(species == "Acanthurus coeruleus") |>
    filter(!is.na(coraltempSST)) |>
    filter(year == 2014)

acanthurus <- sfarrow::read_sf_dataset(acanthurus)
st_crs(acanthurus) <- 4326

period <- data.frame(
    period = rep(c("T1", "T2", "T3", "T4"), each = 3),
    month = 1:12
)

acanthurus <- left_join(acanthurus, period)

ggplot() +
    geom_sf(data = rnaturalearth::ne_countries(returnclass = "sf"),
            color = "gray80", fill = "gray80") +
    geom_sf(data = acanthurus, aes(color = coraltempSST, shape = period), alpha = .5, size = 2) +
    scale_color_viridis_c() +
    coord_sf(xlim = c(-95, -30), ylim = c(-30, 30)) +
    ggtitle("Acanthurus choeruleus", "Year: 2014 - Product: CoralTemp (NOAA)") +
    theme_light()  +
    theme(plot.title = element_text(face = "italic"), legend.position = "bottom")
```
![](images/acanthurus.png)

You can also take advantage of the H3 system to aggregate information in cells.

```r
acanthurus_agg <- acanthurus |>
    sf::st_drop_geometry() |>
    mutate(h3_4 = h3jsr::get_parent(h3_7, res = 4)) |>
    group_by(h3_4) |>
    summarise(mean_sst = mean(coraltempSST))

acanthurus_agg_pol <- h3jsr::cell_to_polygon(acanthurus_agg$h3_4)
acanthurus_agg_pol <- st_as_sf(acanthurus_agg_pol)
acanthurus_agg_pol <- bind_cols(acanthurus_agg_pol, acanthurus_agg)

ggplot() +
    geom_sf(data = rnaturalearth::ne_countries(returnclass = "sf"),
            color = "gray80", fill = "gray80") +
    geom_sf(data = acanthurus_agg_pol, aes(fill = mean_sst)) +
    scale_fill_viridis_c() +
    coord_sf(xlim = c(-95, -30), ylim = c(-30, 30)) +
    ggtitle("Acanthurus choeruleus", "Year: 2014 - Product: CoralTemp (NOAA)") +
    theme_light()  +
    theme(plot.title = element_text(face = "italic"), legend.position = "bottom")
```
![](images/acanthurus_agg.png)

### Python

Static map plot:

``` python
import geopandas as gpd
import pyarrow.dataset as ds
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import contextily as ctx
from palettable.matplotlib import Viridis_10

dataset = ds.dataset('{out_f}', format='parquet', partitioning='hive')
cols = ['geometry', 'species', 'coraltempSST', 'year']
table = dataset.to_table(
    filter=(ds.field('species') == 'Acanthurus chirurgus') &
           (ds.field('year') == 2000) &
           ~ds.field('absence'),
    columns=cols
)
gdf = gpd.GeoDataFrame.from_arrow(table)

values = gdf['coraltempSST']
norm = (values - values.min()) / (values.max() - values.min())

cmap = Viridis_10.mpl_colormap  # Sequential colormap
norm = mcolors.Normalize(vmin=values.min(), vmax=values.max())

gdf = gdf.to_crs(epsg=3857)

fig, ax = plt.subplots(figsize=(10, 8))
sc = gdf.plot(column='coraltempSST', 
              cmap=cmap, 
              norm=norm, 
              markersize=5, 
              legend=False, 
              ax=ax, 
              alpha=0.7)

ctx.add_basemap(ax, source=ctx.providers.CartoDB.Positron, zoom=5)

sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([]) 
cbar = fig.colorbar(sm, ax=ax, orientation='vertical')
cbar.set_label('Coral Temperature SST (°C)')

ax.set_xticks([])
ax.set_yticks([])
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['left'].set_visible(False)
ax.spines['bottom'].set_visible(False)
ax.set_title('Species: Acanthurus chirurgus - Coral Temperature SST')

plt.savefig('images/species_py.png', dpi=150, bbox_inches='tight')
plt.close()
```
![](images/species_py.png)

Dynamic map with Lonboard:

``` python
import geopandas as gpd
import pyarrow.dataset as ds
import lonboard
from lonboard.colormap import apply_continuous_cmap
from palettable.colorbrewer.diverging import BrBG_10

dataset = ds.dataset("{out_f}", format="parquet", partitioning="hive")
cols = ["geometry", "species", "coraltempSST", "year"]
table = dataset.to_table(
    filter=(ds.field("species") == "Acanthurus chirurgus") &
           (ds.field("year") == 2000) &
           ~ds.field("absence"),
    columns=cols
)
gdf = gpd.GeoDataFrame.from_arrow(table)

values = gdf["coraltempSST"]
normalized_values = (values - values.min()) / (values.max() - values.min())

point_layer = lonboard.ScatterplotLayer.from_geopandas(gdf)
point_layer.get_radius = 10000
point_layer.radius_max_pixels = 2
point_layer.get_fill_color = apply_continuous_cmap(normalized_values, BrBG_10, alpha=0.7)

lonboard.Map(point_layer, view_state={"longitude": -75, "latitude": 15, "zoom": 4})
```

![](images/lonboard_py.png)

## Notebooks

Check out other examples of use in our [notebooks](https://github.com/iobis/obistherm/tree/main/notebooks).

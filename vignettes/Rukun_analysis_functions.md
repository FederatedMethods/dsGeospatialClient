Rukun’s_analysis_functions
================
2026-12-17

Rukun’s analysis : Association between access to green space and
childhood asthma using mixed-effects logistic regression models.

This vignettes demonstrates Rukun’s analysis using only example data
set. Data Preperation is not cover only analysis of the data is shown.

UPRN level analysis –\> Area level outputs \## Setup you local opal
instance 1. Install Docker Desktop and R (if not already installed). 2.
Clone the dsGeospatial and dsGeospatialClient repositories. 3. Open the
dsGeospatial project in R and build the server package.

``` r
# r console
# build the dsGeospatial package 
devtools::document()
devtools::check()
devtools::build()
```

``` bash
# Then, in the terminal: Navigate to the directory containing the Dockerfile
# and docker-compose.yml. Move the built package into the Docker build directory.
mv ../../dsGeospatial_0.0.0.9000.tar.gz .

# Build the custom Rock image.

docker build   --platform linux/amd64   -t ds-geospatial-rock:0.0.0.9000   .
docker compose up -d --force-recreate

# Verify that the containers are running.
docker ps


# If method not appearing in localserver
docker cp dsGeospatial_0.0.0.9000.tar.gz \
docker-rock-geospatial-1:/tmp/

# docker exec -u root -it docker-rock-geospatial-1 \
R CMD INSTALL /tmp/dsGeospatial_0.0.0.9000.tar.gz


# Verify 
docker exec -it docker-rock-geospatial-1 R
readLines(system.file("DATASHIELD", package = "dsGeospatial"))
"groupglmerSLMADS2" %in% getNamespaceExports("dsGeospatial")

#restart 
docker restart docker-rock-geospatial-1
```

## Configure Opal:

1.  Open <http://localhost:8880>.
2.  Navigate to Administration → Apps and register the Rock host.
    <http://rock-geospatial:8085>
3.  Navigate to Administration → Apps and register the Rock host.
    <http://rock-grove:8085>
4.  Navigate to Administration → R and verify the profile.
5.  Navigate to Administration → DataSHIELD and activate/initialise the
    profile.

``` r
## Install the client package separately in local machine
## navigate to the cloned dsGeospatialClient 
devtools::install()
```

## Create example data set.

``` r
# retrieve LSOA boundaries for Cheshire and Merseyside
# to reduce coverage, remove names from the `within_names`
cm_lsoa_sf <- boundr::bounds(
  "lsoa",
  within_level = "lad",
  within_names = c(
    "Cheshire East",
    "Cheshire West and Chester",
    "Halton",
    "Knowsley",
    "Liverpool",
    "Sefton",
    "St. Helens",
    "Warrington",
    "Wirral"
  ),
  lookup_year = 2011, # can be either 2011 or 2021
  opts = boundr::boundr_options(resolution = "BFC")
)

# boundr package doesn't seem to work for now, read boundary data from github
cm_lsoa_sf <- readRDS("cm_lsoa_sf.rds") 
library(sf)

liverpool_sf <- cm_lsoa_sf |>
  dplyr::filter(lad22nm %in% "Liverpool")

uprn_gs_sf <- "https://pldr.org/download/2k6r3/n12/UPRN_2_1_greenspace_distances_with_coords.csv" |>
  readr::read_csv() |>
  # convert to spatial object
  sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326) |>
  # add LSOA details
  sf::st_join(cm_lsoa_sf)



qof_asthma_tbl <- "https://pldr.org/download/e6nzv/ng1/QOF_4_03_Asthma_LSOA.csv" |>
  readr::read_csv() |>
  # filter out CM LSOAs
  dplyr::filter(lsoa11 %in% cm_lsoa_sf$lsoa11cd) |>
  # filter out last year
  dplyr::filter(year == 2024)



# set seed for reproducibility
set.seed(20250603)
qof_asthma_cohort_tbl <- qof_asthma_tbl |>
  purrr::pmap(function(lsoa11, den, num, ...) {
    # recalculate pop to be a multiple of 2
    pop <- ifelse(den %% 2 != 0, den + 1, den)
    # extract UPRNs for this LSOA
    uprn_tbl <- uprn_gs_sf |>
      sf::st_drop_geometry() |>
      dplyr::filter(lsoa11cd == lsoa11) |>
      dplyr::mutate(
        dist_gs_dec = dplyr::ntile(distance_local_greenspace, 10)
      ) |>
      dplyr::arrange(dist_gs_dec)
    
    
# create cohort table
    cohort_tbl <- tibble::tibble(
      lsoa11cd = lsoa11,
      sex = rep(c(0, 1), each = pop / 2),
      has_asthma = FALSE,
      uprn = sample(uprn_tbl$UPRN, size = pop, replace = TRUE)
    )
    
# randomly assigned the outcome to `num` patients
    idx <- sample(seq_len(pop), ceiling(num), replace = FALSE)
    cohort_tbl$has_asthma[idx] <- TRUE
    
# randomly re-assigned UPRNs with higher distances to patients with outcome
## create vector of probabilities, so further distances are favoured
    p <- c(0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.1, 0.2, 0.2, 0.2)
    idx_uprn_tile <- sample(1:10, ceiling(num), replace = TRUE, prob = p)
## subset UPRNs with match tile as per 'idx_uprn_tile'
    cohort_tbl$uprn[idx] <- purrr::map(idx_uprn_tile, function(x) {
# subset based on tile decile  
      aux <- dplyr::filter(uprn_tbl, dist_gs_dec == x)
# extract UPRN
      aux$UPRN[sample(seq_len(nrow(aux)), 1)]
    }) |>
      purrr::list_c()
    
# return final cohort table
    return(cohort_tbl)
    }) |>
  purrr::list_c()


qof_asthma_cohort_dist_gs_sf <- qof_asthma_cohort_tbl |>
  dplyr::left_join(uprn_gs_sf, by = c("uprn" = "UPRN", "lsoa11cd")) |>
  dplyr::arrange(lsoa11cd, uprn) |>
  sf::st_as_sf()
```

## Subset the data for needed coloumns.

``` r
library(opalr)
options(nfilter.tab = 3)

dat <- qof_asthma_cohort_dist_gs_sf |> 
  dplyr::select("lsoa11cd", "has_asthma","uprn","distance_local_greenspace", "sex") |> 
  sf::st_drop_geometry() 

# Uploading a subset to save upload time

#dat <- dat |> dplyr::filter(lsoa11cd %in% sample(levels(factor(dat$lsoa11cd)), 35))
dat$row_id <- seq_len(nrow(dat)) # needs a unique row id
```

## Creating project and uploading table.

``` r
opal.project_create(
  o,
  "UPRN",
  database = "mongodb",
  title = NULL,
  description = NULL,
  tags = NULL,
  exportFolder = NULL
)
```

``` r
opal.table_save(
  o,
  dat,
  "UPRN",
  "greenspace_distance_metrics",
  overwrite = TRUE,
  force = TRUE,
  id.name = "row_id"
)
```

## Login

``` r
library(DSOpal)
```

    ## Loading required package: DSI

    ## Loading required package: progress

    ## Loading required package: R6

``` r
library(dsBase)
library(dsBaseClient)


builder <- DSI::newDSLoginBuilder()

builder$append(server = "study1", 
               url = "http://localhost:8880", 
               user = "administrator", 
               password = "password", 
               table = "UPRN.greenspace_distance_metrics", 
               profile = "ds-geospatial")
```

    ## Warning: Secure HTTP connection is recommended: http://localhost:8880

``` r
builder$append(server = "study2", 
               url = "http://localhost:8880", 
               user = "administrator", 
               password = "password", 
               table = "UPRN.greenspace_distance_metrics", 
               profile = "ds-geospatial")
```

    ## Warning: Secure HTTP connection is recommended: http://localhost:8880

``` r
logindata <- builder$build()

conns <- DSI::datashield.login(logins = logindata, assign = TRUE, symbol = "D")
```

    ## 
    ## Logging into the collaborating servers

    ## Warning: Connecting through non-secure http

    ## Warning: Connecting through non-secure http

``` r
ds.colnames("D", conns)
```

    ## $study1
    ## [1] "lsoa11cd"                  "has_asthma"               
    ## [3] "uprn"                      "distance_local_greenspace"
    ## [5] "sex"                      
    ## 
    ## $study2
    ## [1] "lsoa11cd"                  "has_asthma"               
    ## [3] "uprn"                      "distance_local_greenspace"
    ## [5] "sex"

## Test functions

![](Rukun_analysis_functions_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->![](Rukun_analysis_functions_files/figure-gfm/unnamed-chunk-11-2.png)<!-- -->![](Rukun_analysis_functions_files/figure-gfm/unnamed-chunk-11-3.png)<!-- -->

    ##    lsoa11cd complete.counts correlation.coef server
    ## 1 E01006412            1942        0.1734441 study1
    ## 2 E01006413            1604        0.1976998 study1
    ## 3 E01006414            1580        0.1526970 study1
    ## 4 E01006415            2258        0.1595420 study1
    ## 5 E01006416            1702        0.1313776 study1
    ## 6 E01006417            1418        0.1282086 study1

![](Rukun_analysis_functions_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->

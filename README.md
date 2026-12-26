
# monoplotr

<!-- badges: start -->
<!-- badges: end -->

`monoplotr` relates pixel coordinates in an oblique terrestrial or drone
photograph to real-world coordinates on a Digital Elevation Model (DEM) —
a technique known as *monoplotting*.

Given a photograph with:

- a known camera position (e.g. GPS),
- a known focal length,
- a DEM of the area,

the package estimates the unknown camera **orientation** from a set of
ground control points (GCPs) picked manually on the photo and on a
georeferenced image/DEM, via space resection. Once the pose is known, any
pixel in the photo can be projected as a ray that is traced against the
DEM to recover its real-world coordinates.

Status: early development, core geometry (resection + ray-DEM
intersection) validated on synthetic data. Not yet on CRAN.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("jfmas/monoplotr")
```

## Example

``` r
library(monoplotr)
## basic example code
```

# Landslide Geometry Extraction

中文：滑坡主轴线提取

This repository contains Python scripts for extracting landslide main axes and related geometric parameters from polygon boundaries, DEM data, and optional manually prepared start/end points.

本目录包含一组用于滑坡主轴线提取与几何参数计算的 Python 脚本，输入数据主要包括滑坡面要素、DEM 数据，以及可选的人工标注起点/终点文件。

If you use this workflow in academic work, please cite the related paper, thesis, or repository release associated with this method.

如果你将该方法用于论文或报告，请引用对应的论文、仓库版本说明。


## Files

- `lge_v1_batch.py`
  Main batch-processing script harmonized 1:1 with the revised GNHR manuscript: adaptive boundary simplification (`ε = max(L2/20, 0.01)`), automatic (`n = 100`) and manual endpoints, endpoint exclusion (`2ε = L2/10`), CDT, iterative branch pruning with `direct_endpoint_fallback`, concave-boundary containment guard (`midpoint_chain_guard`, `max_outside_m = 0.5`), two-segment slope break (`>= 2` pts/segment), upstream-50% source-area width, two-tier `LGE/MBR` quality flags (`< 0.80` / `0.80–0.90` / `>= 0.90`), and optional `--save-intermediates` export.
- `ellipse_mbr_batch.py`
  Supplementary script for generating equivalent ellipses (`2*sqrt(2*λ)`), minimum bounding rectangles, and related comparison metrics.
- `config.yaml`
  Full parameter specification matching the revised manuscript 1:1.
- `environment.yml` & `requirements.txt`
  Reproducible Conda and pip dependency specifications.
- `FAILURE_MODES.md`
  Documented failure modes, fallback variants, and two-tier `LGE/MBR` quality-control guidelines.
- `data/`
  Bundled runnable Wenchuan sample subset (`Daguangbao`, `Donghekou`, `Maanshi`: polygons, DEMs, and manual start/end points) for immediate verification.

## Method Overview

The main workflow implemented in lge_v1_batch.py is:

1. Read polygon shapefiles in a batch.
2. Infer a suitable UTM projected CRS from each polygon centroid.
3. Find a DEM tile covering the target polygon and reproject it to the working CRS.
4. Determine the landslide head and toe points:
   - preferentially from manually prepared point shapefiles;
   - otherwise from the highest and lowest elevations sampled along the polygon boundary.
5. Simplify the polygon boundary while preserving the head and toe constraints.
6. Build a constrained triangulation from the simplified boundary.
7. Remove branch triangles iteratively to keep the main triangle chain.
8. Reconstruct the main axis from shared-edge midpoints of the cleaned triangle sequence.
9. Sample the DEM along the main axis and fit a two-segment longitudinal profile.
10. Estimate source width and export tables, shapefiles, and figures.

主脚本的基本流程如下：

1. 批量读取滑坡面要素 shp 文件。
2. 根据每个滑坡面质心自动推断合适的 UTM 投影坐标系。
3. 查找覆盖该滑坡范围的 DEM，并重投影到工作坐标系。
4. 确定滑坡起点与终点：
   - 优先读取人工准备的起点/终点 shp；
   - 若缺失，则根据边界高程自动识别最高点和最低点。
5. 在保留起终点约束的前提下简化滑坡边界。
6. 根据简化边界构建约束三角剖分。
7. 迭代剔除分支三角形，保留主三角链。
8. 根据相邻主三角形共边中点重建滑坡主轴线。
9. 沿主轴线提取 DEM 剖面，并进行两段线性拟合。
10. 计算源区宽度，输出表格、矢量和图件结果。

## Requirements

Recommended Python version:

- Python 3.10+

Main Python packages:

- geopandas
- rasterio
- numpy
- shapely
- triangle
- pyproj
- matplotlib
- scipy
- pandas

Example installation:

```bash
pip install geopandas rasterio numpy shapely triangle pyproj matplotlib scipy pandas
```

If you use conda, installing geospatial dependencies through conda-forge is usually more stable.

如果你使用 conda，建议优先通过 conda-forge 安装地理空间相关依赖，以减少 GDAL / PROJ 兼容问题。

## Input Data Layout

The main script supports command-line arguments and uses repo-friendly relative defaults.

默认情况下，主脚本使用当前目录下的相对路径：

```text
./data/
  polygons/   # polygon shapefiles / 滑坡面要素
  dem/        # DEM rasters (.tif)
  points/     # optional start/end point shapefiles
./output/
```

### Polygon shapefiles

- One landslide polygon per shapefile is assumed.
- The script expects Polygon geometry.
- The original polygon files are typically stored in a geographic CRS such as WGS84.

### DEM rasters

- DEM files should be GeoTIFF files.
- At least one DEM tile must fully cover each target landslide polygon.

### Start/end point shapefiles

For a polygon named:

```text
example.shp
```

The optional manually prepared points should be named:

```text
example_start.shp
example_end.shp
```

and placed in the points directory.

If these files are missing or cannot be read, the script will fall back to automatic start/end point estimation from boundary elevation.

## Usage

### Run with default bundled sample data (with intermediate outputs)

```bash
python lge_v1_batch.py --save-intermediates
```

### Run in pure automatic endpoint mode (no manual points)

```bash
python lge_v1_batch.py --point-dir "" --n-samples 100 --save-intermediates
```

### Run with explicit folders

```bash
python lge_v1_batch.py \
  --shp-dir ./data/polygons \
  --dem-dir ./data/dem \
  --point-dir ./data/points \
  --output-dir ./output
```

### Optional optical imagery folder

If optical imagery is available and should be plotted in the plan-view figure:

```bash
python lge_v1_batch.py \
  --shp-dir ./data/polygons \
  --dem-dir ./data/dem \
  --point-dir ./data/points \
  --landsat-dir ./data/landsat \
  --output-dir ./output
```

### Run the ellipse and bounding-rectangle comparison script

```bash
python ellipse_mbr_batch.py
```

### Run the ellipse and bounding-rectangle comparison script with explicit folders

```bash
python ellipse_mbr_batch.py \
  --shp-dir ./data/polygons \
  --dem-dir ./data/dem \
  --output-dir ./output_traditional
```

This supplementary script uses polygon shapefiles and DEM rasters only. It does not require start/end point files.

这个辅助脚本只使用滑坡面要素与 DEM 数据，不需要起点/终点文件。

## Outputs

The main script creates several subfolders inside the output directory:

- output/profile_data/
  CSV files of sampled longitudinal profiles.

- output/shp_data/
  Exported shapefiles for the extracted main line and source-width line.

- output/ParametersTable/
  A cumulative CSV table of geometric and topographic parameters.

- output/Plane_figure/
  Plan-view figures showing the polygon, extracted main line, and source-width line.

- output/Profile_figure/
  Longitudinal profile figures with fitted steep and gentle slope segments.

Typical parameters include:

- steep slope angle
- gentle slope angle
- turning point location
- steep height
- steep runout
- area
- total runout
- fall height
- source width

The supplementary ellipse/rectangle script creates a separate output directory by default:

- output_traditional/png/
  Comparison figures showing the landslide polygon, minimum bounding rectangle, and equivalent ellipse axes.

- output_traditional/shp/
  Exported shapefiles for the rectangle, ellipse, and their inferred sliding/cross axes.

- output_traditional/ParametersTable/tradition_metrics.csv
  Summary table of rectangle- and ellipse-based length and elevation-change metrics.

## Notes for Reuse

- The code is designed for research workflows and may require adaptation for datasets with multiple polygons per file, mixed geometry types, or inconsistent CRS definitions.
- The quality of the extracted main axis depends strongly on polygon quality, DEM coverage, and start/end point reliability.
- The automatic start/end fallback is convenient, but manually prepared points are generally preferable when available.

## Citation and Attribution

If you use this workflow in academic work, please cite the related paper, thesis, or repository release associated with this method.

如果你将该方法用于论文或报告，请引用对应的论文、仓库版本说明。

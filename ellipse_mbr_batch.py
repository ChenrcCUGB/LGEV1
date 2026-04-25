"""
Compare equivalent ellipse and minimum bounding rectangle metrics for landslides.

This script batch-processes polygon shapefiles, derives two simplified geometric
representations, evaluates their principal axes with DEM elevation change, and
exports shapefiles, figures, and a summary CSV table.

批量计算滑坡等效椭圆与最小外接矩形参数。
本脚本会读取滑坡面要素和 DEM 数据，比对两类简化几何表达的主轴与横轴，
并输出 shp、png 及汇总参数表。

Usage / 用法:
    python ellipse_mbr_batch.py \
        --shp-dir ./data/polygons \
        --dem-dir ./data/dem \
        --output-dir ./output_traditional
"""

import argparse
import os
import time

import geopandas as gpd
import matplotlib
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import calculate_default_transform, reproject, Resampling
from shapely.geometry import Polygon, LineString

matplotlib.use('Agg')

# Repo-friendly default paths / 适合公开仓库的默认相对路径。
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(SCRIPT_DIR, "data")

shp_folder_path = os.path.join(DEFAULT_DATA_DIR, "polygons")
dem_folder_path = os.path.join(DEFAULT_DATA_DIR, "dem")
output_folder = os.path.join(SCRIPT_DIR, "output_traditional")


def parse_args():
    """Parse command-line paths / 解析命令行输入输出路径。"""
    parser = argparse.ArgumentParser(
        description="Batch compute equivalent ellipse and minimum bounding rectangle metrics."
    )
    parser.add_argument(
        "--shp-dir",
        default=shp_folder_path,
        help="Directory containing polygon shapefiles / 面要素 shp 文件夹",
    )
    parser.add_argument(
        "--dem-dir",
        default=dem_folder_path,
        help="Directory containing DEM rasters / DEM 栅格文件夹",
    )
    parser.add_argument(
        "--output-dir",
        default=output_folder,
        help="Directory for outputs / 输出结果文件夹",
    )
    return parser.parse_args()


def ensure_output_subdirs(base_output_folder):
    """Create standard output folders / 创建标准输出子目录。"""
    for sub in ["png", "shp", "ParametersTable"]:
        os.makedirs(os.path.join(base_output_folder, sub), exist_ok=True)


def validate_required_directories(paths):
    """Fail fast when required input directories are missing / 缺失输入目录时尽早报错。"""
    for label, path in paths.items():
        if not os.path.isdir(path):
            raise FileNotFoundError(f"Missing required directory for {label}: {path}")


def get_shpfiles(folder):
    """Collect polygon shapefiles from a folder / 收集目录中的面要素 shp 文件。"""
    shp_files = []
    for file in os.listdir(folder):
        if file.endswith('.shp'):
            path = os.path.join(folder, file)
            try:
                gdf = gpd.read_file(path)
                if gdf.geometry.type.unique()[0] == 'Polygon':
                    shp_files.append(file)
            except Exception as e:
                print(f"Unable to read {path}: {e}")
    return shp_files


def get_utm_zone(shp_file_path):
    """Infer a UTM EPSG code from polygon centroid / 根据质心推断 UTM EPSG。"""
    origin_shp = gpd.read_file(shp_file_path)
    centroid = origin_shp.geometry.unary_union.centroid
    zone_number = int((centroid.x + 180) / 6) + 1
    if centroid.y < 0:
        return f'EPSG:327{zone_number}'
    return f'EPSG:326{zone_number}'


def find_and_reproject_dem(shp_file_path, target_crs, temp_dem_path):
    """Find a covering DEM tile and reproject it to the working CRS.

    中文：找到覆盖目标滑坡的 DEM，并重投影到当前工作坐标系。
    """
    vector_data = gpd.read_file(shp_file_path)
    vector_bounds = vector_data.total_bounds
    matching_dem = None
    for dem_file in os.listdir(dem_folder_path):
        if not dem_file.endswith('.tif'):
            continue
        dem_path = os.path.join(dem_folder_path, dem_file)
        with rasterio.open(dem_path) as src:
            bounds = src.bounds
            if (
                bounds.left <= vector_bounds[0]
                and bounds.bottom <= vector_bounds[1]
                and bounds.right >= vector_bounds[2]
                and bounds.top >= vector_bounds[3]
            ):
                matching_dem = dem_path
                break
    if not matching_dem:
        raise FileNotFoundError("No corresponding DEM found.")

    if os.path.exists(temp_dem_path):
        os.remove(temp_dem_path)

    with rasterio.open(matching_dem) as src:
        transform, width, height = calculate_default_transform(
            src.crs, target_crs, src.width, src.height, *src.bounds
        )
        kwargs = src.meta.copy()
        kwargs.update({'crs': target_crs, 'transform': transform, 'width': width, 'height': height})
        with rasterio.open(temp_dem_path, 'w', **kwargs) as dst:
            for band_index in range(1, src.count + 1):
                reproject(
                    source=rasterio.band(src, band_index),
                    destination=rasterio.band(dst, band_index),
                    src_transform=src.transform,
                    src_crs=src.crs,
                    dst_transform=transform,
                    dst_crs=target_crs,
                    resampling=Resampling.nearest,
                )


def sample_elevation_along_line(line, dem_path, n_samples=60):
    """Sample elevations along a line / 沿线段等间距提取高程。"""
    distances = np.linspace(0, line.length, n_samples)
    points = [line.interpolate(distance) for distance in distances]
    elevations = []
    with rasterio.open(dem_path) as src:
        for point in points:
            row, col = src.index(point.x, point.y)
            if 0 <= row < src.height and 0 <= col < src.width:
                value = src.read(1, window=((row, row + 1), (col, col + 1)))[0][0]
                if value != src.nodata:
                    elevations.append(float(value))
    return elevations


def elevation_change(elevations):
    """Return elevation range / 返回高程变化量。"""
    if len(elevations) < 2:
        return 0.0
    return float(np.max(elevations) - np.min(elevations))


def calculate_minimum_bounding_rectangle(shp_file_path, target_crs):
    """Calculate the minimum rotated rectangle and its two axes.

    中文：计算最小外接矩形及其两条对边中点连线轴。
    """
    gdf = gpd.read_file(shp_file_path).to_crs(target_crs)
    convex_hull = gdf.unary_union.convex_hull
    mbr = convex_hull.minimum_rotated_rectangle
    coords = list(mbr.exterior.coords)

    edge_lengths = [
        np.sqrt((coords[i][0] - coords[i - 1][0]) ** 2 + (coords[i][1] - coords[i - 1][1]) ** 2)
        for i in range(1, 5)
    ]

    mid_01 = ((coords[0][0] + coords[1][0]) / 2, (coords[0][1] + coords[1][1]) / 2)
    mid_23 = ((coords[2][0] + coords[3][0]) / 2, (coords[2][1] + coords[3][1]) / 2)
    mid_12 = ((coords[1][0] + coords[2][0]) / 2, (coords[1][1] + coords[2][1]) / 2)
    mid_30 = ((coords[3][0] + coords[0][0]) / 2, (coords[3][1] + coords[0][1]) / 2)

    axis_a = LineString([mid_01, mid_23])
    axis_b = LineString([mid_12, mid_30])
    return mbr, axis_a, axis_b, edge_lengths[0], edge_lengths[1]


def calculate_ellipse_parameters(shp_file_path, target_crs):
    """Calculate equivalent ellipse parameters from polygon coordinates.

    中文：基于多边形边界协方差矩阵计算等效椭圆参数。
    """
    scale_factor = 2
    origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
    geometry = origin_shp.geometry.iloc[0]
    coords = np.array(geometry.exterior.coords)
    x, y = coords[:, 0], coords[:, 1]
    shifted_x, shifted_y = np.roll(x, -1), np.roll(y, -1)
    area = 0.5 * np.sum(x * shifted_y - shifted_x * y)
    centroid_x = (1 / (6 * area)) * np.sum((x + shifted_x) * (x * shifted_y - shifted_x * y))
    centroid_y = (1 / (6 * area)) * np.sum((y + shifted_y) * (x * shifted_y - shifted_x * y))
    centroid = np.array([centroid_x, centroid_y])
    cov_matrix = np.cov(coords.T[:2])
    eigvals, eigvecs = np.linalg.eig(cov_matrix)
    sorted_indices = np.argsort(eigvals)[::-1]
    eigvals_sorted = eigvals[sorted_indices]
    eigvecs_sorted = eigvecs[:, sorted_indices]
    long_axis = 2 * np.sqrt(eigvals_sorted[0] * scale_factor)
    short_axis = 2 * np.sqrt(eigvals_sorted[1] * scale_factor)
    rotation = eigvecs_sorted
    return centroid, long_axis, short_axis, rotation


def ellipse_to_polygon(centroid, long_axis, short_axis, rotation, n=360):
    """Convert ellipse parameters to a polygon / 将等效椭圆参数转为多边形。"""
    theta = np.linspace(0, 2 * np.pi, n)
    points = np.array([np.cos(theta), np.sin(theta)])
    scaling = np.diag([long_axis / 2, short_axis / 2])
    points_transformed = rotation @ scaling @ points + centroid.reshape(-1, 1)
    return Polygon(points_transformed.T)


def main():
    """Batch entry point / 批处理主入口。"""
    global shp_folder_path, dem_folder_path, output_folder

    args = parse_args()
    shp_folder_path = os.path.abspath(args.shp_dir)
    dem_folder_path = os.path.abspath(args.dem_dir)
    output_folder = os.path.abspath(args.output_dir)

    validate_required_directories({
        "polygon shapefiles": shp_folder_path,
        "DEM rasters": dem_folder_path,
    })
    ensure_output_subdirs(output_folder)

    shp_files = get_shpfiles(shp_folder_path)
    print(f"共找到 {len(shp_files)} 个面要素 shp 文件")

    csv_data = []
    failed_files = []
    total_start = time.time()

    for shp_file in shp_files:
        shp_file_path = os.path.join(shp_folder_path, shp_file)
        name = os.path.splitext(shp_file)[0]
        case_start = time.time()
        print(f"\n处理: {name}")

        try:
            target_crs = get_utm_zone(shp_file_path)
            temp_dem_path = os.path.join(output_folder, 'temp_dem_proj.tif')
            find_and_reproject_dem(shp_file_path, target_crs, temp_dem_path)

            # Use elevation difference along candidate axes to identify the
            # likely sliding direction for each simplified geometry.
            # 通过候选轴线上的高差判断简化几何中的潜在滑动方向轴。
            mbr, axis_a, axis_b, edge_len_a, edge_len_b = calculate_minimum_bounding_rectangle(
                shp_file_path, target_crs
            )

            elev_a = sample_elevation_along_line(axis_a, temp_dem_path)
            elev_b = sample_elevation_along_line(axis_b, temp_dem_path)
            change_a = elevation_change(elev_a)
            change_b = elevation_change(elev_b)

            if change_a >= change_b:
                rect_sliding_axis = axis_a
                rect_cross_axis = axis_b
                rect_sliding_len = axis_a.length
                rect_cross_len = axis_b.length
                rect_sliding_elev_change = change_a
                rect_cross_elev_change = change_b
            else:
                rect_sliding_axis = axis_b
                rect_cross_axis = axis_a
                rect_sliding_len = axis_b.length
                rect_cross_len = axis_a.length
                rect_sliding_elev_change = change_b
                rect_cross_elev_change = change_a

            rect_L_long = max(edge_len_a, edge_len_b)
            rect_L_short = min(edge_len_a, edge_len_b)

            centroid, long_axis_len, short_axis_len, rotation = calculate_ellipse_parameters(
                shp_file_path, target_crs
            )
            long_pt1 = centroid - rotation[:, 0] * long_axis_len / 2
            long_pt2 = centroid + rotation[:, 0] * long_axis_len / 2
            short_pt1 = centroid - rotation[:, 1] * short_axis_len / 2
            short_pt2 = centroid + rotation[:, 1] * short_axis_len / 2
            ellipse_long_line = LineString([long_pt1, long_pt2])
            ellipse_short_line = LineString([short_pt1, short_pt2])

            elev_long = sample_elevation_along_line(ellipse_long_line, temp_dem_path)
            elev_short = sample_elevation_along_line(ellipse_short_line, temp_dem_path)
            change_long = elevation_change(elev_long)
            change_short = elevation_change(elev_short)

            ellipse_sliding_is_long = change_long >= change_short
            if ellipse_sliding_is_long:
                ellipse_sliding_axis = ellipse_long_line
                ellipse_cross_axis = ellipse_short_line
                ellipse_sliding_len = long_axis_len
                ellipse_cross_len = short_axis_len
                ellipse_sliding_elev_change = change_long
                ellipse_cross_elev_change = change_short
            else:
                ellipse_sliding_axis = ellipse_short_line
                ellipse_cross_axis = ellipse_long_line
                ellipse_sliding_len = short_axis_len
                ellipse_cross_len = long_axis_len
                ellipse_sliding_elev_change = change_short
                ellipse_cross_elev_change = change_long

            shp_out_dir = os.path.join(output_folder, "shp")
            gpd.GeoDataFrame([{'geometry': mbr}], crs=target_crs).to_file(
                os.path.join(shp_out_dir, f"{name}_mbr.shp")
            )

            gpd.GeoDataFrame([{
                'geometry': rect_sliding_axis,
                'sliding': 1,
                'length_m': round(rect_sliding_len, 2),
                'elev_chg': round(rect_sliding_elev_change, 2),
            }], crs=target_crs).to_file(os.path.join(shp_out_dir, f"{name}_mbr_sliding_axis.shp"))

            gpd.GeoDataFrame([{
                'geometry': rect_cross_axis,
                'sliding': 0,
                'length_m': round(rect_cross_len, 2),
                'elev_chg': round(rect_cross_elev_change, 2),
            }], crs=target_crs).to_file(os.path.join(shp_out_dir, f"{name}_mbr_cross_axis.shp"))

            ellipse_poly = ellipse_to_polygon(centroid, long_axis_len, short_axis_len, rotation)
            gpd.GeoDataFrame([{'geometry': ellipse_poly}], crs=target_crs).to_file(
                os.path.join(shp_out_dir, f"{name}_ellipse.shp")
            )

            gpd.GeoDataFrame([{
                'geometry': ellipse_sliding_axis,
                'sliding': 1,
                'length_m': round(ellipse_sliding_len, 2),
                'elev_chg': round(ellipse_sliding_elev_change, 2),
            }], crs=target_crs).to_file(os.path.join(shp_out_dir, f"{name}_ellipse_sliding_axis.shp"))

            gpd.GeoDataFrame([{
                'geometry': ellipse_cross_axis,
                'sliding': 0,
                'length_m': round(ellipse_cross_len, 2),
                'elev_chg': round(ellipse_cross_elev_change, 2),
            }], crs=target_crs).to_file(os.path.join(shp_out_dir, f"{name}_ellipse_cross_axis.shp"))

            gdf_plot = gpd.read_file(shp_file_path).to_crs(target_crs)
            fig, ax = plt.subplots(figsize=(8, 8))
            gdf_plot.plot(ax=ax, facecolor='lightyellow', edgecolor='black', linewidth=1.5, label='Landslide')

            rect_x, rect_y = mbr.exterior.xy
            ax.plot(rect_x, rect_y, color='red', linewidth=1.5, label='Min Bounding Rect')
            ax.plot(
                *rect_sliding_axis.xy,
                color='darkred',
                linewidth=2.0,
                linestyle='-',
                label=f'Rect Sliding ({rect_sliding_len:.0f}m, ΔH={rect_sliding_elev_change:.0f}m)',
            )
            ax.plot(
                *rect_cross_axis.xy,
                color='red',
                linewidth=1.5,
                linestyle='--',
                label=f'Rect Cross   ({rect_cross_len:.0f}m, ΔH={rect_cross_elev_change:.0f}m)',
            )

            ellipse_patch = matplotlib.patches.Ellipse(
                xy=centroid,
                width=long_axis_len,
                height=short_axis_len,
                angle=np.degrees(np.arctan2(*rotation[:, 0][::-1])),
                edgecolor='blue',
                facecolor='none',
                linewidth=1.5,
                label='Equiv Ellipse',
            )
            ax.add_patch(ellipse_patch)

            ax.plot(
                *ellipse_sliding_axis.xy,
                color='darkblue',
                linewidth=2.0,
                linestyle='-',
                label=f'Ellipse Sliding ({ellipse_sliding_len:.0f}m, ΔH={ellipse_sliding_elev_change:.0f}m)',
            )
            ax.plot(
                *ellipse_cross_axis.xy,
                color='blue',
                linewidth=1.5,
                linestyle='--',
                label=f'Ellipse Cross   ({ellipse_cross_len:.0f}m, ΔH={ellipse_cross_elev_change:.0f}m)',
            )

            ax.set_aspect('equal', adjustable='datalim')
            ax.legend(fontsize=7, loc='best')
            ax.set_title(name, fontsize=10)
            plt.tight_layout()
            plt.savefig(os.path.join(output_folder, "png", f"{name}.png"), dpi=150)
            plt.close(fig)

            csv_data.append({
                'Name': name,
                'rect_L_long (m)': round(rect_L_long, 2),
                'rect_L_short (m)': round(rect_L_short, 2),
                'rect_sliding_axis_len (m)': round(rect_sliding_len, 2),
                'rect_cross_axis_len (m)': round(rect_cross_len, 2),
                'rect_sliding_elev_chg (m)': round(rect_sliding_elev_change, 2),
                'rect_cross_elev_chg (m)': round(rect_cross_elev_change, 2),
                'ellipse_long_axis (m)': round(long_axis_len, 2),
                'ellipse_short_axis (m)': round(short_axis_len, 2),
                'ellipse_sliding_axis_len (m)': round(ellipse_sliding_len, 2),
                'ellipse_cross_axis_len (m)': round(ellipse_cross_len, 2),
                'ellipse_sliding_elev_chg (m)': round(ellipse_sliding_elev_change, 2),
                'ellipse_cross_elev_chg (m)': round(ellipse_cross_elev_change, 2),
                'rect_sliding_is_axis_a': int(change_a >= change_b),
                'ellipse_sliding_is_long_axis': int(ellipse_sliding_is_long),
            })

            if os.path.exists(temp_dem_path):
                os.remove(temp_dem_path)

            case_elapsed = time.time() - case_start
            print(f"  [{name}] 完成，耗时 {case_elapsed:.1f} 秒")

        except Exception as e:
            case_elapsed = time.time() - case_start
            print(f"  [{name}] 失败：{e}（耗时 {case_elapsed:.1f} 秒）")
            failed_files.append({'File Name': shp_file, 'Error Message': str(e)})

    csv_path = os.path.join(output_folder, "ParametersTable", "tradition_metrics.csv")
    pd.DataFrame(csv_data).to_csv(csv_path, index=False, encoding='utf-8-sig')
    print(f"\n参数表已保存至: {csv_path}")

    if failed_files:
        fail_path = os.path.join(output_folder, "failed_files_record.csv")
        pd.DataFrame(failed_files).to_csv(fail_path, index=False, encoding='utf-8')
        print(f"失败记录已保存至: {fail_path}")

    total_elapsed = time.time() - total_start
    print(f"\n========== 运行汇总 ==========")
    print(f"总案例数：{len(shp_files)} 个")
    print(f"成功完成：{len(csv_data)} 个")
    print(f"失败案例：{len(failed_files)} 个")
    print(f"总耗时：{int(total_elapsed // 60)} 分 {total_elapsed % 60:.1f} 秒")
    print("==============================")


if __name__ == "__main__":
    main()
"""
Batch extraction of landslide main axis and geometric parameters.

This script derives a main axis from landslide polygons by combining
boundary simplification, constrained triangulation, branch pruning,
and DEM-based profile analysis.

批量提取滑坡主轴线与几何参数。
本脚本基于滑坡边界简化、约束三角剖分、分支三角形剔除和 DEM 剖面分析，
自动提取主轴线及若干形态学参数。

Usage / 用法:
    python lge_v1_batch.py \
        --shp-dir ./data/polygons \
        --dem-dir ./data/dem \
        --point-dir ./data/points \
        --output-dir ./output
"""

import argparse
import os
import geopandas as gpd
import rasterio
from rasterio.plot import show as rio_show
from rasterio.warp import calculate_default_transform, reproject, Resampling
import numpy as np
from shapely.geometry import Polygon, Point, LineString
from shapely.ops import transform
import triangle as tr  
import pyproj
from zipfile import ZipFile
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
import matplotlib.colors as mcolors
import matplotlib.cm as cm
from scipy.stats import linregress
import math
import pandas as pd
import csv
import time
#import logging


matplotlib.use('Agg') #生成图形而不需要显示图形

#logging.basicConfig(level=logging.DEBUG, format='%(asctime)s - %(levelname)s - %(message)s')
# Global runtime configuration / 全局运行配置。
# These defaults are repo-friendly and do not expose personal directories.
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA_DIR = os.path.join(SCRIPT_DIR, "data")

output_folder = os.path.join(SCRIPT_DIR, "output")
shp_folder_path = os.path.join(DEFAULT_DATA_DIR, "polygons")
dem_folder_path = os.path.join(DEFAULT_DATA_DIR, "dem")
kmz_folder_path = os.path.join(DEFAULT_DATA_DIR, "points")
landsat_folder = ""  # Optional optical imagery directory / 可选光学影像目录


def parse_args():
    """Parse command-line arguments for公开发布版本的路径配置.

    English:
        Accept external input/output directories instead of relying on
        machine-specific absolute paths.

    中文：
        通过命令行传入输入输出目录，避免依赖任何个人电脑上的绝对路径。
    """
    parser = argparse.ArgumentParser(
        description="Batch extract landslide main axes and topographic parameters."
    )
    parser.add_argument("--shp-dir", default=shp_folder_path,
                        help="Directory containing polygon shapefiles / 面要素 shp 文件夹")
    parser.add_argument("--dem-dir", default=dem_folder_path,
                        help="Directory containing DEM rasters / DEM 栅格文件夹")
    parser.add_argument("--point-dir", default=kmz_folder_path,
                        help="Optional directory containing start/end point shapefiles / 可选起终点 shp 文件夹")
    parser.add_argument("--landsat-dir", default="",
                        help="Optional optical imagery directory / 可选光学影像文件夹")
    parser.add_argument("--output-dir", default=output_folder,
                        help="Directory for all outputs / 输出结果文件夹")
    parser.add_argument("--n-samples", type=int, default=100,
                        help="Number of equally spaced boundary samples for automatic endpoints (default: 100)")
    parser.add_argument("--max-outside-m", type=float, default=0.5,
                        help="Max allowed outside excursion (m) for concave-boundary guard (default: 0.5)")
    parser.add_argument("--save-intermediates", action="store_true",
                        help="Save simplified boundary, initial CDT, and pruned core triangles to output/intermediates/")
    return parser.parse_args()


def ensure_directory(path):
    """Create an output directory when needed / 若目录不存在则创建。"""
    if path and not os.path.exists(path):
        os.makedirs(path)
        print(f"已创建输出文件夹: {path}")


def validate_required_directories(paths):
    """Validate required inputs before batch processing starts.

    English:
        Public code should fail fast with a clear message when required
        input folders are missing.

    中文：
        公开代码在缺失输入目录时应尽早报错，并给出清晰提示。
    """
    for label, path in paths.items():
        if not os.path.isdir(path):
            raise FileNotFoundError(f"Missing required directory for {label}: {path}")



# 读取文件夹中所有面要素shp文件的命令，返回 shp_files 列表
def get_shpfiles(shp_folder_path):
    """Collect polygon shapefiles from a directory / 收集目录中的多边形 shp 文件。"""
    # 检索shp文件夹(shp_folder_path)下的所有面要素shp文件。
    shp_files = []
    checked_files = 0
    for file in os.listdir(shp_folder_path):
        if file.endswith('.shp'):
            file_path = os.path.join(shp_folder_path, file)
            try:
                gdf = gpd.read_file(file_path)
                if gdf.geometry.type.unique()[0] == 'Polygon':
                    shp_files.append(file)
            except Exception as e:
                print(f"Unable to read {file_path}: {e}")
        checked_files += 1
    return shp_files

# 找到投影坐标系的命令，返回对应utm坐标系
def get_utm_zone(shp_file_path):
    """Infer a UTM CRS from polygon centroid / 根据面要素质心推断 UTM 投影。"""
    origin_shp = gpd.read_file(shp_file_path)
    centroid = origin_shp.geometry.unary_union.centroid
    longitude=centroid.x
    latitude=centroid.y
    zone_number = int((longitude + 180) / 6) + 1
    if latitude < 0:
        epsg_code = f'EPSG:327{zone_number}'  # 南半球
    else:
        epsg_code = f'EPSG:326{zone_number}'  # 北半球
    return epsg_code

# 找到对应dem文件的命令，返回 temp_dem_path路径
def find_and_reproject_dem_auto3(shp_file_path, target_crs):
    """Find a covering DEM tile and reproject it to the working CRS.

    中文：找到覆盖目标滑坡范围的 DEM，并重投影到当前计算坐标系。
    """
    vector_data = gpd.read_file(shp_file_path)
    vector_bounds = vector_data.total_bounds
    dem_files = [f for f in os.listdir(dem_folder_path) if f.endswith('.tif')] #遍历文件夹下所有文件
    matching_dem = None
    for dem_file in dem_files:
        dem_path = os.path.join(dem_folder_path, dem_file)
        with rasterio.open(dem_path) as src:
            dem_bounds = src.bounds
            if (dem_bounds.left <= vector_bounds[0] and
                dem_bounds.bottom <= vector_bounds[1] and
                dem_bounds.right >= vector_bounds[2] and
                dem_bounds.top >= vector_bounds[3]):
                matching_dem = dem_path
                break
    if not matching_dem:
        raise FileNotFoundError("No corresponding DEM found.")
    
    print(f"Find the corresponding DEM: {matching_dem}")

    # 修复Bug2：统一 temp_dem_path 路径，改为在 output_folder 内
    temp_dem_path = os.path.join(output_folder, 'temp_dem_proj.tif')
    if os.path.exists(temp_dem_path):
        os.remove(temp_dem_path)
    
    with rasterio.open(matching_dem) as src:
        transform, width, height = calculate_default_transform(
            src.crs, target_crs, src.width, src.height, *src.bounds
        )
        kwargs = src.meta.copy()
        kwargs.update({
            'crs': target_crs,
            'transform': transform,
            'width': width,
            'height': height
        })
        with rasterio.open(temp_dem_path, 'w', **kwargs) as dst:
            for i in range(1, src.count + 1):
                reproject(
                    source=rasterio.band(src, i),
                    destination=rasterio.band(dst, i),
                    src_transform=src.transform,
                    src_crs=src.crs,
                    dst_transform=transform,
                    dst_crs=target_crs,
                    resampling=Resampling.nearest
                )
        print("Get the matching dem file")
        return temp_dem_path

# 根据最高点和最低点查找start_point和end_point，返回 start_point,end_point,max_elevation,min_elevation
def find_start_and_end_points_auto3(shp_file_path, temp_dem_path, target_crs, num_points=100):
    """Estimate head and toe points from boundary elevations / 基于边界高程估算起止点。"""
    origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
    polygon = origin_shp.geometry.iloc[0]
    boundary_line = polygon.boundary
    length = boundary_line.length
    distances = np.linspace(0, length, num_points)
    points = [boundary_line.interpolate(distance) for distance in distances]

    with rasterio.open(temp_dem_path) as src:
        if origin_shp.crs != src.crs:
            print("Transforming shapefile coordinates to match DEM CRS")
            project = pyproj.Transformer.from_crs(origin_shp.crs, src.crs, always_xy=True).transform
            points = [transform(project, point) for point in points]

        elevations = []
        for point in points:
            row, col = src.index(point.x, point.y)
            if 0 <= row < src.height and 0 <= col < src.width:
                elevation = src.read(1, window=((row, row+1), (col, col+1)))[0][0]
                if elevation != src.nodata:
                    elevations.append((point, elevation))

    if not elevations:
        raise ValueError("No valid elevation data found along the boundary.")

    start_point = max(elevations, key=lambda x: x[1])
    end_point = min(elevations, key=lambda x: x[1])
    max_elevation = start_point[1]
    min_elevation = end_point[1]
    start_point = start_point[0]
    end_point = end_point[0]
    return start_point, end_point, max_elevation, min_elevation

def find_start_and_end_points_shp_auto3(shp_file, temp_dem_path, target_crs):
    """Read user-supplied start/end points from shapefiles / 从外部 shp 读取起终点。"""
    # 读取 shp_folder_path 下 {shp_file}_start.shp 文件
    shp_file_base = os.path.splitext(shp_file)[0]  # 去掉文件的后缀
    start_shp = f"{shp_file_base}_start.shp"
    start_shp_path = os.path.join(kmz_folder_path, start_shp)
    end_shp = f"{shp_file_base}_end.shp"
    end_shp_path = os.path.join(kmz_folder_path, end_shp)

    try:  # 读取 SHP 文件
        start_point = read_shp_point(start_shp_path, target_crs)
        start_point = Point(start_point.x, start_point.y)
        end_point = read_shp_point(end_shp_path, target_crs)
        end_point = Point(end_point.x, end_point.y)
        max_elevation = extract_elevation(temp_dem_path, start_point)
        min_elevation = extract_elevation(temp_dem_path, end_point)
        # print(f"成功读取 {shp_file} 对应起点终点 SHP 文件")
        return start_point, end_point, max_elevation, min_elevation
    except Exception as e:
        print(f"Error reading SHP files or extracting elevation: {e}")
        return None, None, None, None

def read_shp_point(shp_path, target_crs):
    gdf = gpd.read_file(shp_path)
    if gdf.crs is None:
        gdf.set_crs('EPSG:4326', inplace=True)  # 设置默认的 CRS
    point_geom = gdf.geometry.iloc[0]
    point_series = gpd.GeoSeries([point_geom], crs=gdf.crs).to_crs(target_crs)
    return point_series.iloc[0]

def extract_elevation(dem_path, point):
    with rasterio.open(dem_path) as dem_src:
        row, col = dem_src.index(point.x, point.y)
        elevation = dem_src.read(1)[row, col]
        return elevation

def calculate_simple_shape_auto3(shp_file_path, target_crs, start_point, end_point):
    """Simplify polygon boundary while preserving start/end anchors.

    中文：在保留起点和终点约束的前提下，对滑坡边界进行适度简化。
    """
    try:
        # 计算等效椭圆
        origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
        centroid, long_axis, short_axis, rotation = calculate_ellipse_parameters(shp_file_path, target_crs)
        # 计算简化图形 (adaptive tolerance = max(L2/20, 0.01), exclusion buffer = 2*tolerance = L2/10)
        tolerance = max(short_axis / 20.0, 0.01)
        shp_simplified = origin_shp.simplify(tolerance, preserve_topology=True).geometry.iloc[0]
        if shp_simplified.geom_type == "MultiPolygon":
            shp_simplified = max(shp_simplified.geoms, key=lambda p: p.area)
        boundary_line = shp_simplified.exterior
        raw_vertices = list(boundary_line.coords)[:-1]
        vertices = [(coord[0], coord[1]) for coord in raw_vertices]
        vertices = list(dict.fromkeys(vertices))

        distance_threshold = max(tolerance * 2.0, 1e-6)  # 2*epsilon (= L2/10)
        points_list = [(start_point, "start_point"), (end_point, "end_point")] + [(Point(vertex), None) for vertex in vertices]
        points_list_filtered = []

        for point, label in points_list:
            if label or (point.distance(start_point) > distance_threshold and point.distance(end_point) > distance_threshold):
                points_list_filtered.append((point, label))
        points_list_filtered.sort(key=lambda x: boundary_line.project(x[0]))

        # Fallback if aggressive simplification leaves fewer than 3 vertices
        if len(points_list_filtered) < 3:
            orig_ring = origin_shp.geometry.iloc[0].exterior
            orig_verts = list(dict.fromkeys((c[0], c[1]) for c in list(orig_ring.coords)[:-1]))
            pts = [(start_point, "start_point"), (end_point, "end_point")] + [(Point(v), None) for v in orig_verts]
            points_list_filtered = [
                (p, lbl) for p, lbl in pts
                if lbl or (p.distance(start_point) > 1e-6 and p.distance(end_point) > 1e-6)
            ]
            points_list_filtered.sort(key=lambda x: orig_ring.project(x[0]))
        simpleshape_points = points_list_filtered
        return simpleshape_points
    except Exception as e:
        print(f"创建简化图形时发生异常: {e}")
        return None

def calculate_ellipse_parameters(shp_file_path, target_crs):
    """Calculate equivalent ellipse parameters / 计算等效椭圆参数。"""
    # 计算等效椭圆
    scale_factor = 2
    origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
    geometry = origin_shp.geometry.iloc[0]
    # 计算多边形质心
    coords = np.array(geometry.exterior.coords)
    x, y = coords[:, 0], coords[:, 1]
    shifted_x, shifted_y = np.roll(x, -1), np.roll(y, -1)
    A = 0.5 * np.sum(x * shifted_y - shifted_x * y)
    Cx = (1 / (6 * A)) * np.sum((x + shifted_x) * (x * shifted_y - shifted_x * y))
    Cy = (1 / (6 * A)) * np.sum((y + shifted_y) * (x * shifted_y - shifted_x * y))
    centroid = np.array([Cx, Cy])
    # 计算协方差矩阵及其特征值和特征向量
    cov_matrix = np.cov(coords.T[:2]) 
    eigvals, eigvecs = np.linalg.eig(cov_matrix)
    # 确保特征向量按特征值大小排序（最大的特征值对应长轴）
    sorted_indices = np.argsort(eigvals)[::-1]
    eigvals_sorted = eigvals[sorted_indices]
    eigvecs_sorted = eigvecs[:, sorted_indices]
    # 计算长轴和短轴
    long_axis = 2 * np.sqrt(eigvals_sorted[0] * scale_factor)
    short_axis = 2 * np.sqrt(eigvals_sorted[1] * scale_factor)
    rotation = eigvecs_sorted
    print("计算等效椭圆成功")
    return centroid, long_axis, short_axis, rotation

# 修复Problem6：将 target_crs 作为参数显式传入，消除隐式全局依赖
def CreatDT_auto3(simpleshape_points, target_crs):
    """Build constrained triangulation from simplified boundary points.

    中文：根据简化边界点构建约束三角剖分。
    """
    def create_triangles(DT_points):
        vertices = np.array([(point.x, point.y) for point, _ in DT_points])
        #print(vertices)
        segments = [(i, (i + 1) % len(vertices)) for i in range(len(vertices))]
        #print(segments)
        triangulation_input = {"vertices": vertices, "segments": segments}
        #print(triangulation_input)
        del vertices
        del segments
        #print(triangulation_input)
        triangulation_result = tr.triangulate(triangulation_input, 'p')
        
        print("triangulation_result成功")

        triangles_list = []
        for tri in triangulation_result['triangles']:
            tri_points = triangulation_result['vertices'][tri]
            triangle = Polygon(tri_points)
            triangles_list.append({'geometry': triangle})
        try:
            triangles_gdf = gpd.GeoDataFrame(triangles_list, crs=target_crs)
            return triangles_gdf
        except Exception as e:
            print(f"德劳内三角形出错：{e}")
            return None
        
    try:
        print("开始绘制德劳内三角形")
        delaunay_triangles = create_triangles(simpleshape_points)
        # 绘制德劳内三角形
        return delaunay_triangles
    except Exception as e:
        print(f"程序运行时发生异常: {e}")
        return None

def remove_branch_triangles_auto3(delaunay_triangles, start_point, end_point):
    """Iteratively remove dangling triangles / 迭代删除枝状三角形。"""
    try:
        start_point = Point(start_point) if not isinstance(start_point, Point) else start_point  # 确保 start_point 是 Point 对象
        end_point = Point(end_point) if not isinstance(end_point, Point) else end_point

        Main_delaunay_triangles = delaunay_triangles.copy()  # 复制一份德劳内三角形数据
        while True:
            # 建立一个字典来统计每个顶点的出现次数
            vertex_count = {}

            # 遍历所有三角形的所有顶点并进行计数
            for triangle in Main_delaunay_triangles.geometry:
                for coord in triangle.exterior.coords[:-1]:
                    point = (coord[0], coord[1])  # 使用坐标元组而非 Point 对象
                    if point not in vertex_count:
                        vertex_count[point] = 0
                    vertex_count[point] += 1

            # 找出需要移除的三角形的索引
            to_remove = []
            for idx, triangle in Main_delaunay_triangles.iterrows():
                for coord in triangle.geometry.exterior.coords[:-1]:
                    point = (coord[0], coord[1])  # 使用坐标元组
                    # 如果某个顶点仅出现在一个三角形中，且它不是 start_point 或 end_point，则标记该三角形为待删除
                    if vertex_count[point] == 1 and point != (start_point.x, start_point.y) and point != (end_point.x, end_point.y):
                        to_remove.append(idx)
                        break

            # 如果没有找到任何三角形需要移除，则退出循环
            if not to_remove:
                break
            # 从 GeoDataFrame 中移除标记的三角形并重新分配
            Main_delaunay_triangles = Main_delaunay_triangles.drop(to_remove).reset_index(drop=True)
        return Main_delaunay_triangles
    except Exception as e:
        print(f"移除分支三角形发生异常:{e}")
        return None

def CreatMainLine_auto3(Main_delaunay_triangles, start_point, end_point, boundary_polygon=None, max_outside_m=0.5):
    """Create the main skeleton line from cleaned triangles with pruning fallback
    and concave-boundary containment guard (R2-1).

    Returns:
        (LineString, variant_str) where variant_str is one of:
        'standard_skeleton', 'midpoint_chain_guard', or 'direct_endpoint_fallback'.
    """
    start_2d_point = Point(start_point.x, start_point.y)
    end_2d_point = Point(end_point.x, end_point.y)

    # R2-1 Safeguard 1: direct-endpoint fallback when iterative pruning empties triangles
    if Main_delaunay_triangles is None or len(Main_delaunay_triangles) == 0:
        return LineString([start_2d_point, end_2d_point]), "direct_endpoint_fallback"

    try:
        triangles_gdf_cleaned = Main_delaunay_triangles.reset_index(drop=True)
        triangles_gdf_cleaned['label'] = -1
        start_triangle_idx = None

        for idx, triangle in triangles_gdf_cleaned.iterrows():
            for coord in triangle.geometry.exterior.coords:
                vertex = Point(coord[:2])
                if vertex == start_2d_point:
                    start_triangle_idx = idx
                    break
            if start_triangle_idx is not None:
                break

        if start_triangle_idx is None:
            return LineString([start_2d_point, end_2d_point]), "direct_endpoint_fallback"

        queue = [start_triangle_idx]
        label = 1
        triangles_gdf_cleaned.at[start_triangle_idx, 'label'] = label
        while queue:
            current_idx = queue.pop(0)
            current_triangle = triangles_gdf_cleaned.loc[current_idx].geometry
            for idx, triangle in triangles_gdf_cleaned.iterrows():
                if triangles_gdf_cleaned.at[idx, 'label'] == -1:
                    intersection = current_triangle.intersection(triangle.geometry)
                    if isinstance(intersection, LineString) and intersection.length > 0:
                        label += 1
                        triangles_gdf_cleaned.at[idx, 'label'] = label
                        queue.append(idx)

        Main_triangles = triangles_gdf_cleaned[triangles_gdf_cleaned['label'] > 0].sort_values(by='label').reset_index(drop=True)
        if Main_triangles.empty:
            return LineString([start_2d_point, end_2d_point]), "direct_endpoint_fallback"

        shared_edges = []
        tolerance = 1e-7
        for i in range(len(Main_triangles) - 1):
            current_triangle = Main_triangles.iloc[i].geometry
            next_triangle = Main_triangles.iloc[i + 1].geometry
            intersection = current_triangle.intersection(next_triangle)
            if isinstance(intersection, LineString) and intersection.length > 0:
                shared_edges.append(intersection)

        midpoints = [edge.interpolate(0.5, normalized=True) for edge in shared_edges]
        buffered_triangles = [tri.geometry.buffer(tolerance) for tri in Main_triangles.itertuples()]
        midlines = []
        for i in range(1, len(Main_triangles) - 1):
            triangle_buff = buffered_triangles[i]
            points_in_triangle = [pt for pt in midpoints if triangle_buff.contains(pt)]
            if len(points_in_triangle) == 2:
                midlines.append(LineString(points_in_triangle))

        midpoints_of_midlines = [line.interpolate(0.5, normalized=True) for line in midlines]
        path_points = [start_2d_point] + midpoints_of_midlines + [end_2d_point]
        Main_line = LineString(path_points)
        variant = "standard_skeleton"

        # R2-1 Safeguard 2: concave-boundary containment guard
        if boundary_polygon is not None and not boundary_polygon.is_empty and len(midpoints) > 0:
            outside_part = Main_line.difference(boundary_polygon.buffer(1e-6))
            if not outside_part.is_empty and outside_part.length > max_outside_m:
                fallback_line = LineString([start_2d_point] + midpoints + [end_2d_point])
                fb_outside = fallback_line.difference(boundary_polygon.buffer(1e-6))
                if fb_outside.is_empty or fb_outside.length < outside_part.length:
                    Main_line = fallback_line
                    variant = "midpoint_chain_guard"

        return Main_line, variant
    except Exception as e:
        print(f"构建中位线出错，启用起终点保底回退：{e}")
        return LineString([start_2d_point, end_2d_point]), "direct_endpoint_fallback"

def get_profile_auto3(Main_line, temp_dem_path):
    """Sample DEM elevations along the main line / 沿主轴线提取地形剖面。"""
    # 提取剖面线
    interval = 50 # 每 50 米一个间距
    # 初始化距离数组，从 0 到线段长度，每隔 interval 距离取一个值
    distances = list(np.arange(0, Main_line.length, interval))
    # 确保终点被包含
    if Main_line.length not in distances:
        distances.append(Main_line.length)
    # 通过插值函数生成等间距点
    points = [Main_line.interpolate(distance) for distance in distances]
    # 读取高程数据
    elevations = []
    with rasterio.open(temp_dem_path) as src:
        for point in points:
            row, col = src.index(point.x, point.y)
            elevation = src.read(1, window=((row, row + 1), (col, col + 1)))[0][0]
            if elevation != src.nodata:
                elevations.append(elevation)
            else:
                elevations.append(np.nan)
    profile_data = pd.DataFrame({'Distance': distances, 'Elevation': elevations})
    return profile_data

# 修复Problem6：将 target_crs 作为参数显式传入
def calculate_slope_auto3(Main_line, temp_dem_path, max_elevation, min_elevation, shp_file_path, target_crs):
    """Estimate two-segment profile slopes and summary metrics.

    中文：对纵剖面进行两段线性拟合，并计算关键地形指标。
    """
    # 定义一个查找剖面线转折点的函数
    def find_turning_point(x_data, y_data):
        valid = np.isfinite(x_data) & np.isfinite(y_data)
        x_data = x_data[valid]
        y_data = y_data[valid]
        if len(y_data) < 5:
            if len(y_data) >= 2:
                s, _, _, _, _ = linregress(x_data, y_data)
                ang = math.degrees(math.atan(s))
                mid = len(y_data) // 2
                return s, ang, s, ang, x_data[mid], y_data[mid], y_data[0] - y_data[mid], x_data[mid] - x_data[0]
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

        min_error = float('inf')
        optimal_index = 2
        optimal_slope_1 = 0.0
        optimal_slope_2 = 0.0

        # Require >= 2 points per segment (i in [2, len-2))
        for i in range(2, len(y_data) - 2):
            x1 = x_data[:i] - x_data[i]
            y1 = y_data[:i] - y_data[i]
            x2 = x_data[i:] - x_data[i]
            y2 = y_data[i:] - y_data[i]

            slope1, intercept1, _, _, _ = linregress(x1, y1)
            slope2, intercept2, _, _, _ = linregress(x2, y2)

            error1 = float(np.sum((slope1 * x1 + intercept1 - y1) ** 2))
            error2 = float(np.sum((slope2 * x2 + intercept2 - y2) ** 2))
            total_error = error1 + error2

            if total_error < min_error:
                min_error = total_error
                optimal_index = i
                optimal_slope_1 = slope1
                optimal_slope_2 = slope2

        turnPointX = x_data[optimal_index]
        turnPointY = y_data[optimal_index]
        angle1 = math.degrees(math.atan(optimal_slope_1))
        angle2 = math.degrees(math.atan(optimal_slope_2))
        steepheight = y_data[0] - turnPointY
        steeprunout = turnPointX - x_data[0]
        return optimal_slope_1, angle1, optimal_slope_2, angle2, turnPointX, turnPointY, steepheight, steeprunout

    profile_data = get_profile_auto3(Main_line, temp_dem_path)
    # 计算剖面图参数
    results = find_turning_point(profile_data['Distance'].to_numpy(), profile_data['Elevation'].to_numpy())
    Slope01 = results[0] # 陡坡斜率
    Slope02 = results[2] # 缓坡斜率
    SteepSlope_slope_deg = results[1]
    GentleSlpoe_slope_deg = results[3]
    turnPointX = results[4]
    turnPointY = results[5]
    steepheight = results[6]
    steeprunout = results[7]

    # 显示shp_file_path的shp文件的长度
    fallheight = max_elevation - min_elevation
    main_line_gdf = gpd.GeoDataFrame(geometry=[Main_line], crs=target_crs)
    # 测量 main_line_gdf 长度
    main_line_length = main_line_gdf.length.iloc[0]
    vector_data = gpd.read_file(shp_file_path).to_crs(target_crs)
    vector_area = vector_data.area.sum()  # 计算总面积
    shp_file = os.path.splitext(os.path.basename(shp_file_path))[0]

    CharTable = pd.DataFrame({
        "Name": ["Steep Slope (deg)", "Gentle Slope (deg)", "Turn Point X", "Turn Point Y", "Steep Height", "Steep Runout", "Area", "Runout", "Fall Height"],
        shp_file: [SteepSlope_slope_deg, GentleSlpoe_slope_deg, turnPointX, turnPointY, steepheight, steeprunout, vector_area, main_line_length, fallheight]
    }) # chartable只是缺少sourcewidth
    
    return CharTable, turnPointX, turnPointY, Slope01, Slope02

# 修复Problem6：将 target_crs 作为参数显式传入
def get_source_width_auto3(Main_line, turnPointX, shp_file_path, CharTable, target_crs):
    """Measure representative source-area width / 计算代表性源区宽度。"""
    num_lines = 10 
    distances = np.linspace(0, turnPointX, num_lines) # 只从起点开始到turnPointX结束
    points = [Main_line.interpolate(distance) for distance in distances] # 从主轴线上提取点
    origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
    width_lines = []
    line1_segments = []
    line2_segments = []
    centroid, long_axis, short_axis, rotation = calculate_ellipse_parameters(shp_file_path, target_crs)

    for point in points:
        proj_dist = Main_line.project(point)
        if proj_dist == 0:
            seg_start = point
            seg_end = Main_line.interpolate(proj_dist + 1e-6)
        elif proj_dist == Main_line.length:
            seg_start = Main_line.interpolate(proj_dist - 1e-6)
            seg_end = point
        else:
            seg_start = Main_line.interpolate(proj_dist - 1e-6)
            seg_end = Main_line.interpolate(proj_dist + 1e-6)

        dx = seg_end.x - seg_start.x
        dy = seg_end.y - seg_start.y

        perp_dx = -dy
        perp_dy = dx

        len_vect = np.hypot(perp_dx, perp_dy)
        perp_dx /= len_vect
        perp_dy /= len_vect

        line1 = LineString([point, Point(point.x + perp_dx * short_axis, point.y + perp_dy * short_axis)])
        line2 = LineString([point, Point(point.x - perp_dx * short_axis, point.y - perp_dy * short_axis)])

        line1_segments.append(line1)
        line2_segments.append(line2)

        # 找到交点
        intersection1 = line1.intersection(origin_shp.geometry.iloc[0])
        intersection2 = line2.intersection(origin_shp.geometry.iloc[0])
        
        if intersection1.is_empty or (intersection1.geom_type not in ['MultiLineString', 'LineString']):
            continue
        if intersection2.is_empty or (intersection2.geom_type not in ['MultiLineString', 'LineString']):
            continue

        pt1 = None
        pt2 = None

        if intersection1.geom_type == 'MultiLineString':
            first_segment = intersection1.geoms[0]
        else:
            first_segment = intersection1

        if first_segment.geom_type == 'LineString':
            pt1 = Point(first_segment.coords[-1])

        if intersection2.geom_type == 'MultiLineString':
            first_segment = intersection2.geoms[0]
        else:
            first_segment = intersection2

        if first_segment.geom_type == 'LineString':
            pt2 = Point(first_segment.coords[-1])

        if pt1 and pt2:
            width_line = LineString([pt1, pt2])
            width_lines.append(width_line)

    if len(width_lines) > 0:
        half_index = max(1, len(width_lines) // 2)
        first_half_lines = width_lines[:half_index]
        max_width_line = max(first_half_lines, key=lambda x: x.length)
        Max_Source_width = max_width_line.length
    else:
        max_width_line = None
        Max_Source_width = 0.0

    # Two-tier LGE/MBR major-axis quality control (validated on n = 167 cases)
    poly = origin_shp.geometry.iloc[0]
    mbr_coords = list(poly.minimum_rotated_rectangle.exterior.coords)[:4]
    mbr_major = max(
        float(np.hypot(mbr_coords[(i + 1) % 4][0] - mbr_coords[i][0], mbr_coords[(i + 1) % 4][1] - mbr_coords[i][1]))
        for i in range(4)
    )
    lge_mbr_ratio = float(Main_line.length / mbr_major) if mbr_major > 0 else float("nan")
    if lge_mbr_ratio < 0.80:
        qa_flag = "severe_anomaly"
    elif lge_mbr_ratio < 0.90:
        qa_flag = "marginal_review"
    else:
        qa_flag = "high_confidence"

    shp_file = os.path.splitext(os.path.basename(shp_file_path))[0]
    extra_rows = pd.DataFrame({
        "Name": ["Source Width (m)", "MBR Major Axis (m)", "LGE/MBR Ratio", "Quality Flag"],
        shp_file: [Max_Source_width, mbr_major, round(lge_mbr_ratio, 4), qa_flag],
    })
    geometryPara = pd.concat([CharTable, extra_rows], ignore_index=True)
    print("计算源区宽度与质控标签成功")
    return geometryPara, max_width_line

# 已经得到了表格数据，接下来是保存文件模块
# 修复Problem4 & Problem6：将 turnPointX/Y, Slope01/02, target_crs 作为参数传入，移除 global 声明
def Savefiles_auto3(geometryPara, shp_file_path, Main_line, max_width_line, temp_dem_path,
                    turnPointX, turnPointY, Slope01, Slope02, target_crs):
    """Persist vector, table, and figure outputs / 保存矢量、表格与图件结果。"""
    # 检查output_folder下是否有"profile_data"、"shp_data"、"ParametersTable"文件夹，没有则创建
    folders = ["profile_data", "shp_data", "ParametersTable", "Plane_figure", "Profile_figure"]
    # 遍历每个文件夹名称，检查是否存在，如果不存在则创建
    for folder in folders:
        folder_path = os.path.join(output_folder, folder)
        if not os.path.exists(folder_path):
            os.makedirs(folder_path)
            print(f"Create folder: {folder_path}")
        else:
            print(f"folder is existing: {folder_path}")

    # 保存剖面csv数据到指定文件夹
    profile_data = get_profile_auto3(Main_line, temp_dem_path)
    shp_file = os.path.basename(shp_file_path)
    profile_filename = shp_file.replace('.shp', '_profile.csv')
    profile_file_path = os.path.join(output_folder, "profile_data", profile_filename)
    profile_data.to_csv(profile_file_path, index=False)
    print(f"{shp_file}保存剖面数据成功")

    # 保存主轴线shp文件 
    mainline_filename = shp_file.replace('.shp', '_mainline.shp')
    mainline_file_path = os.path.join(output_folder, "shp_data", mainline_filename)
    main_line_gdf = gpd.GeoDataFrame(geometry=[Main_line], crs=target_crs)
    main_line_gdf.to_file(mainline_file_path)
    print(f"{shp_file}保存主轴线shp文件成功")
    
    # 保存源区宽度shp文件
    if max_width_line is not None:
        sourcewidth_filename = shp_file.replace('.shp', '_sourcewidth.shp')
        sourcewidth_file_path = os.path.join(output_folder, "shp_data", sourcewidth_filename)
        sourcewidth_gdf = gpd.GeoDataFrame(geometry=[max_width_line], crs=target_crs)
        sourcewidth_gdf.to_file(sourcewidth_file_path)
        print(f"{shp_file}保存源区宽度shp文件成功")

    # 保存参数表格
    ParaTable_file_path = os.path.join(output_folder, "ParametersTable", "ParametersTable.csv")
    # 确保父目录存在
    parent_directory = os.path.dirname(ParaTable_file_path)
    if not os.path.exists(parent_directory):
        os.makedirs(parent_directory)
    shp_file_name = os.path.splitext(os.path.basename(shp_file_path))[0]

    # 如果文件不存在，则新建一个空的 CSV 文件
    if not os.path.exists(ParaTable_file_path):
        # 创建一个空的 DataFrame 并写入文件
        geometryPara[["Name"]].to_csv(ParaTable_file_path, index=False)
        print(f"{ParaTable_file_path} is created successfully")
        existing_data = geometryPara[["Name"]].copy() 
    else:
        # 检查第一列是否和 geometryPara["Name"] 一致
        existing_data = pd.read_csv(ParaTable_file_path)
        if "Name" not in existing_data.columns or not existing_data["Name"].equals(geometryPara["Name"]):
            # 清除这个 CSV 文件并重新创建一个符合要求的 CSV 文件
            geometryPara[["Name"]].to_csv(ParaTable_file_path, index=False)
            existing_data = geometryPara[["Name"]].copy()
            '''
            print(f"{ParaTable_file_path} Parameter column has been updated.")
        else:
            print(f"{ParaTable_file_path} is existing.")
            '''

    # 将 'geometryPara' 的 'shp_file' 列添加到 existing_data
    shp_file_name = os.path.splitext(os.path.basename(shp_file_path))[0]
    if shp_file_name in existing_data.columns:
        print(f"Column '{shp_file_name}' already exists in {ParaTable_file_path}. Updating its values.")
    else:
        print(f"Adding new column '{shp_file_name}' to {ParaTable_file_path}.")

    # 合并操作：对 'Name' 列进行匹配
    geometryPara.set_index("Name", inplace=True)
    existing_data.set_index("Name", inplace=True)
    # 更新或添加新的列
    existing_data[shp_file_name] = geometryPara[shp_file_name]
    # 恢复索引
    existing_data.reset_index(inplace=True)
    # 保存更新后的 CSV 文件
    existing_data.to_csv(ParaTable_file_path, index=False)
    print(f"Updated {ParaTable_file_path} with new data.")

    # 提取光学遥感影像
    def plot_shapefile_with_optical_image(shp_file_path, landsat_folder, target_crs):
        """Overlay shapefile on optical imagery when available / 如有光学影像则叠加绘制。"""
        # 读取 shapefile
        origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
        
        # 找到经纬度匹配的 tif 文件
        vector_bounds = origin_shp.total_bounds
        matching_tif = None
        for file in os.listdir(landsat_folder):
            if file.endswith('.tif'):
                tif_path = os.path.join(landsat_folder, file)
                with rasterio.open(tif_path) as src:
                    tif_bounds = src.bounds
                    if (tif_bounds.left <= vector_bounds[0] and
                        tif_bounds.bottom <= vector_bounds[1] and
                        tif_bounds.right >= vector_bounds[2] and
                        tif_bounds.top >= vector_bounds[3]):
                        matching_tif = tif_path
                        break
        
        if not matching_tif:
            return None
        
        # 读取并改变坐标系统到 target_crs 下
        with rasterio.open(matching_tif) as src:
            transform, width, height = calculate_default_transform(
                src.crs, target_crs, src.width, src.height, *src.bounds
            )
            kwargs = src.meta.copy()
            kwargs.update({
                'crs': target_crs,
                'transform': transform,
                'width': width,
                'height': height
            })
            
            temp_tif_path = os.path.join(os.path.dirname(output_folder), 'temp_LD9_reprojected.tif')
            with rasterio.open(temp_tif_path, 'w', **kwargs) as dst:
                for i in range(1, src.count + 1):
                    reproject(
                        source=rasterio.band(src, i),
                        destination=rasterio.band(dst, i),
                        src_transform=src.transform,
                        src_crs=src.crs,
                        dst_transform=transform,
                        dst_crs=target_crs,
                        resampling=Resampling.bilinear
                    )
            matching_tif = temp_tif_path
            return matching_tif
        
    matching_tif = plot_shapefile_with_optical_image(shp_file_path, landsat_folder, target_crs) if landsat_folder else None
    if matching_tif is not None:
        # 创建平面图
        # 读取 shapefile
        origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
        fig, ax = plt.subplots()
        origin_shp.plot(ax=ax, facecolor='none', edgecolor='black', linewidth=1, label='Shapefile')
        with rasterio.open(matching_tif) as src:
            rio_show(src, ax=ax)
    else:
        origin_shp = gpd.read_file(shp_file_path).to_crs(target_crs)
        fig, ax = plt.subplots()
        origin_shp.plot(ax=ax, facecolor='none', edgecolor='black', linewidth=1, label='Shapefile')

    # 绘制 Main_line
    if Main_line is not None:
        ax.plot(*Main_line.xy, color='blue', linestyle='-', linewidth=2, label='Main Line')
    else:
        print("Main_line is None")

    # 绘制最大宽度线
    if max_width_line is not None: 
        x, y = max_width_line.xy
        ax.plot(x, y, color='red', linestyle='-', linewidth=2, label='Max Width Line')
    else:
        print("max_width_line is None")

    ax.set_title(f"{shp_file_name} Plane Figure")
    planefilename = f"{shp_file_name}.png"
    plane_figure_path = os.path.join(output_folder, "Plane_figure", planefilename)
    plt.savefig(plane_figure_path)
    plt.close(fig)
    print(f"{shp_file}平面图绘制成功")

    # 绘制并保存剖面图
    fig, ax = plt.subplots()
    # 检查 profile_data 是否为空
    if profile_data.empty:
        print("profile_data is empty")
        return
    # 绘制剖面数据
    ax.scatter(profile_data['Distance'], profile_data['Elevation'], color='blue', s=10, label='Data points')

    # 绘制拟合的斜率线
    x_vals = np.array([0, turnPointX])
    y_vals = Slope01 * (x_vals - turnPointX) + turnPointY
    ax.plot(x_vals, y_vals, color='red', linestyle='-', label='Steep Slope')  
    x_vals = np.array([turnPointX, max(profile_data['Distance'])])
    y_vals = Slope02 * (x_vals - turnPointX) + turnPointY
    ax.plot(x_vals, y_vals, color='yellow', linestyle='-', label='Gentle Slope')
    ax.set_title(f"{shp_file_name} Profile Figure")

    profilefilename = f"{shp_file_name}_profile.png"
    profile_figure_path = os.path.join(output_folder, "Profile_figure", profilefilename)
    plt.savefig(profile_figure_path)
    plt.close(fig)

    # 修复Bug2：使用传入的 temp_dem_path 参数删除临时文件，路径与创建时一致
    if os.path.exists(temp_dem_path):
        try:
            os.remove(temp_dem_path)
            print(f"Successfully deleted {temp_dem_path}")
        except Exception as e:
            print(f"Failed to delete {temp_dem_path}: {e}")
    print(f"{shp_file}剖面图绘制成功")

def main():
    """Main batch entry point / 批处理主入口。"""
    global output_folder, shp_folder_path, dem_folder_path, kmz_folder_path, landsat_folder

    args = parse_args()
    output_folder = os.path.abspath(args.output_dir)
    shp_folder_path = os.path.abspath(args.shp_dir)
    dem_folder_path = os.path.abspath(args.dem_dir)
    kmz_folder_path = os.path.abspath(args.point_dir)
    landsat_folder = os.path.abspath(args.landsat_dir) if args.landsat_dir else ""

    validate_required_directories({
        "polygon shapefiles": shp_folder_path,
        "DEM rasters": dem_folder_path,
    })
    ensure_directory(output_folder)
    if args.save_intermediates:
        ensure_directory(os.path.join(output_folder, "intermediates"))

    shp_files = get_shpfiles(shp_folder_path)
    print(shp_files)
    failed_files = []
    successful_count = 0
    total_start_time = time.time()

    for shp_file in shp_files:
        case_start_time = time.time()
        try:
            shp_file_path = os.path.join(shp_folder_path, shp_file)
            target_crs = get_utm_zone(shp_file_path)
            temp_dem_path = find_and_reproject_dem_auto3(shp_file_path, target_crs)

            print("开始查找起点终点")
            start_point = end_point = max_elevation = min_elevation = None
            if kmz_folder_path and os.path.isdir(kmz_folder_path):
                start_point, end_point, max_elevation, min_elevation = find_start_and_end_points_shp_auto3(
                    shp_file, temp_dem_path, target_crs
                )

            if start_point is None or end_point is None:
                print(f"{shp_file} 未找到有效起终点文件，转为自动识别 (n={args.n_samples})")
                start_point, end_point, max_elevation, min_elevation = find_start_and_end_points_auto3(
                    shp_file_path, temp_dem_path, target_crs, num_points=args.n_samples
                )

            simpleshape_points = calculate_simple_shape_auto3(shp_file_path, target_crs, start_point, end_point)
            print("简化图形绘制成功")

            delaunay_triangles = CreatDT_auto3(simpleshape_points, target_crs)
            print("德劳内三角剖分成功")

            Main_delaunay_triangles = remove_branch_triangles_auto3(delaunay_triangles, start_point, end_point)
            print("移除分支三角形成功")

            boundary_poly = gpd.read_file(shp_file_path).to_crs(target_crs).geometry.iloc[0]
            Main_line, variant = CreatMainLine_auto3(
                Main_delaunay_triangles,
                start_point,
                end_point,
                boundary_polygon=boundary_poly,
                max_outside_m=args.max_outside_m,
            )
            print(f"创建主轴线成功 (variant={variant})")

            if args.save_intermediates:
                base = os.path.splitext(shp_file)[0]
                inter_dir = os.path.join(output_folder, "intermediates")
                gpd.GeoDataFrame(geometry=[Polygon([(p.x, p.y) for p, _ in simpleshape_points])], crs=target_crs).to_file(
                    os.path.join(inter_dir, f"{base}_simplified.shp")
                )
                if delaunay_triangles is not None and not delaunay_triangles.empty:
                    delaunay_triangles.to_file(os.path.join(inter_dir, f"{base}_cdt.shp"))
                if Main_delaunay_triangles is not None and not Main_delaunay_triangles.empty:
                    Main_delaunay_triangles.to_file(os.path.join(inter_dir, f"{base}_pruned_core.shp"))

            profile_data = get_profile_auto3(Main_line, temp_dem_path)
            print("读取剖面数据成功")
            CharTable, turnPointX, turnPointY, Slope01, Slope02 = calculate_slope_auto3(
                Main_line, temp_dem_path, max_elevation, min_elevation, shp_file_path, target_crs)
            print("计算坡度成功")
            geometryPara, max_width_line = get_source_width_auto3(
                Main_line, turnPointX, shp_file_path, CharTable, target_crs)
            var_row = pd.DataFrame({"Name": ["Reconstruction Variant"], os.path.splitext(shp_file)[0]: [variant]})
            geometryPara = pd.concat([geometryPara, var_row], ignore_index=True)
            Savefiles_auto3(geometryPara, shp_file_path, Main_line, max_width_line, temp_dem_path,
                            turnPointX, turnPointY, Slope01, Slope02, target_crs)
            successful_count += 1
            case_elapsed = time.time() - case_start_time
            print(f"[{shp_file}] 完成，耗时 {case_elapsed:.1f} 秒")
        except Exception as e:
            error_message = str(e)
            case_elapsed = time.time() - case_start_time
            print(f" can't create the main axis for {shp_file} : {error_message}（耗时 {case_elapsed:.1f} 秒）")
            failed_files.append({"File Name": shp_file, "Error Message": error_message})

    if failed_files:
        failed_files_df = pd.DataFrame(failed_files)
        failed_files_path = os.path.join(output_folder, "failed_files_record.csv")
        failed_files_df.to_csv(failed_files_path, index=False, encoding="utf-8")
        print(f"记录失败文件至: {failed_files_path}")
    else:
        print("Note: All of files have been computed successfully")

    total_elapsed = time.time() - total_start_time
    total_minutes = int(total_elapsed // 60)
    total_seconds = total_elapsed % 60
    print("\n========== 运行汇总 ==========")
    print(f"总案例数：{len(shp_files)} 个")
    print(f"成功完成：{successful_count} 个")
    print(f"失败案例：{len(failed_files)} 个")
    print(f"总耗时：{total_minutes} 分 {total_seconds:.1f} 秒")
    print("==============================")


if __name__ == "__main__":
    main()

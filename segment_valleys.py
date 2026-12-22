from pathlib import Path

import geopandas as gpd
import numpy as np
from matplotlib import pyplot as plt
from pyproj import CRS, Transformer
from rasterio.features import geometry_mask, shapes as raster_shapes
from rasterio.transform import array_bounds
from scipy.ndimage import (
    distance_transform_edt,
    gaussian_filter,
    label,
    map_coordinates,
)
from shapely.geometry import LineString, shape
from shapely.ops import unary_union

from beam import utils


def thin_binary_mask(mask: np.ndarray) -> np.ndarray:
    """Reduce each foreground region to a one-pixel-wide skeleton."""
    image = np.pad(np.asarray(mask, dtype=bool), 1)
    while True:
        changed = False
        neighbors = (
            image[:-2, 1:-1],
            image[:-2, 2:],
            image[1:-1, 2:],
            image[2:, 2:],
            image[2:, 1:-1],
            image[2:, :-2],
            image[1:-1, :-2],
            image[:-2, :-2],
        )
        neighbor_count = sum(neighbor.astype(np.uint8) for neighbor in neighbors)
        transitions = sum(
            (~neighbors[index] & neighbors[(index + 1) % 8]).astype(np.uint8)
            for index in range(8)
        )
        north, _, east, _, south, _, west, _ = neighbors
        center = image[1:-1, 1:-1]
        remove = (
            center
            & (neighbor_count >= 2)
            & (neighbor_count <= 6)
            & (transitions == 1)
            & ~(north & east & south)
            & ~(east & south & west)
        )
        if remove.any():
            center[remove] = False
            changed = True

        neighbors = (
            image[:-2, 1:-1],
            image[:-2, 2:],
            image[1:-1, 2:],
            image[2:, 2:],
            image[2:, 1:-1],
            image[2:, :-2],
            image[1:-1, :-2],
            image[:-2, :-2],
        )
        neighbor_count = sum(neighbor.astype(np.uint8) for neighbor in neighbors)
        transitions = sum(
            (~neighbors[index] & neighbors[(index + 1) % 8]).astype(np.uint8)
            for index in range(8)
        )
        north, _, east, _, south, _, west, _ = neighbors
        center = image[1:-1, 1:-1]
        remove = (
            center
            & (neighbor_count >= 2)
            & (neighbor_count <= 6)
            & (transitions == 1)
            & ~(north & east & west)
            & ~(north & south & west)
        )
        if remove.any():
            center[remove] = False
            changed = True
        if not changed:
            return image[1:-1, 1:-1]


def skeleton_paths(
    skeleton: np.ndarray,
    pixel_width_m: float,
    pixel_height_m: float,
) -> list[tuple[list[tuple[int, int]], float]]:
    """Return maximal paths between skeleton endpoints or junctions."""
    nodes = {tuple(point) for point in np.argwhere(skeleton)}
    if not nodes:
        return []

    adjacency = {}
    for row, col in nodes:
        neighbors = []
        for delta_row in (-1, 0, 1):
            for delta_col in (-1, 0, 1):
                neighbor = (row + delta_row, col + delta_col)
                if neighbor == (row, col) or neighbor not in nodes:
                    continue
                if delta_row and delta_col and (
                    (row + delta_row, col) in nodes
                    or (row, col + delta_col) in nodes
                ):
                    continue
                distance = np.hypot(
                    delta_col * pixel_width_m,
                    delta_row * pixel_height_m,
                )
                neighbors.append((neighbor, distance))
        adjacency[(row, col)] = neighbors

    critical_nodes = {
        node for node, neighbors in adjacency.items() if len(neighbors) != 2
    }
    visited_edges = set()
    paths = []

    def edge_key(start, end):
        return (start, end) if start < end else (end, start)

    for start in sorted(critical_nodes):
        for first, first_length in adjacency[start]:
            if edge_key(start, first) in visited_edges:
                continue
            visited_edges.add(edge_key(start, first))
            path = [start, first]
            length = first_length
            previous, current = start, first
            while current not in critical_nodes:
                following_options = [
                    (node, distance)
                    for node, distance in adjacency[current]
                    if node != previous
                ]
                if len(following_options) != 1:
                    break
                following, edge_length = following_options[0]
                visited_edges.add(edge_key(current, following))
                path.append(following)
                length += edge_length
                previous, current = current, following
            if len(path) > 1:
                paths.append((path, length))

    if not critical_nodes:
        start = min(nodes)
        first, first_length = adjacency[start][0]
        path = [start, first]
        length = first_length
        previous, current = start, first
        while current != start:
            options = [
                (node, distance)
                for node, distance in adjacency[current]
                if node != previous
            ]
            if not options:
                break
            following, edge_length = options[0]
            if following == start:
                length += edge_length
                break
            path.append(following)
            length += edge_length
            previous, current = current, following
        paths.append((path, length))

    return paths


def empty_valleys() -> gpd.GeoDataFrame:
    return gpd.GeoDataFrame(
        columns=[
            "valley_id",
            "beam_width_change_m",
            "length_m",
            "median_width_m",
            "cross_valley_prominence_m",
            "geometry",
        ],
        geometry="geometry",
        crs="EPSG:4326",
    )


def empty_valley_centerlines() -> gpd.GeoDataFrame:
    return gpd.GeoDataFrame(
        columns=["valley_id", "geometry"],
        geometry="geometry",
        crs="EPSG:4326",
    )


def segment_valleys_with_centerlines(
    polygon: gpd.GeoDataFrame,
    map_obj: utils.Map,
    min_length_m: float | None = None,
    max_width_m: float | None = None,
    background_scale_m: float | None = None,
    min_width_change_m: float | None = None,
    min_width_change_fraction: float = 0.1,
    min_aspect_ratio: float = 1.75,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """Return detected valley polygons and their accepted skeleton centerlines."""
    if polygon.crs is None:
        raise ValueError("Input polygon must have a coordinate reference system.")
    if min_length_m is not None and min_length_m <= 0:
        raise ValueError("Minimum valley length must be positive.")
    if max_width_m is not None and max_width_m <= 0:
        raise ValueError("Maximum valley width must be positive.")
    if background_scale_m is not None and background_scale_m <= 0:
        raise ValueError("Background scale must be positive.")
    if min_width_change_m is not None and min_width_change_m < 0:
        raise ValueError("Minimum beam-width change must not be negative.")
    if min_width_change_fraction < 0:
        raise ValueError("Beam-width thresholds must not be negative.")
    if min_aspect_ratio < 1:
        raise ValueError("Minimum valley aspect ratio must be at least 1.")

    polygon_wgs84 = polygon.to_crs("EPSG:4326").geometry.union_all()
    polygon_raster = gpd.GeoSeries(
        [polygon_wgs84], crs="EPSG:4326"
    ).to_crs(map_obj.depth_crs).iloc[0]
    raster = np.asarray(map_obj.depth_raster, dtype=float)
    if raster.ndim != 2:
        raise ValueError("Map depth raster must be a two-dimensional array.")

    inside_polygon = geometry_mask(
        [polygon_raster],
        out_shape=raster.shape,
        transform=map_obj.depth_transform,
        invert=True,
    )
    valid = inside_polygon & np.isfinite(raster) & (raster < 0)
    if not valid.any():
        return empty_valleys(), empty_valley_centerlines()

    depth_m = -raster
    widths_m = np.interp(
        depth_m,
        map_obj._beam_depths,
        map_obj._beam_extinctions,
        left=np.nan,
    ) * depth_m
    valid &= np.isfinite(widths_m)
    if not valid.any():
        return empty_valleys(), empty_valley_centerlines()

    typical_width_m = float(np.median(widths_m[valid]))
    if not np.isfinite(typical_width_m) or typical_width_m <= 0:
        raise ValueError("Map returned no positive beam widths in the input polygon.")

    terrain_valid = np.isfinite(raster) & (raster < 0)
    noise_sigma = 1.5
    noise_weights = gaussian_filter(
        valid.astype(float), sigma=noise_sigma
    )
    smooth_noise_depth = gaussian_filter(
        np.where(valid, depth_m, 0.0), sigma=noise_sigma
    ) / np.maximum(noise_weights, 1e-12)
    depth_residuals = depth_m[valid] - smooth_noise_depth[valid]
    residual_median = float(np.median(depth_residuals))
    minimum_cross_valley_prominence_m = 5 * float(
        np.median(np.abs(depth_residuals - residual_median))
    )

    center_lon, center_lat = polygon_wgs84.centroid.coords[0]
    metric_crs = CRS.from_proj4(
        f"+proj=aeqd +lat_0={center_lat} +lon_0={center_lon} "
        "+datum=WGS84 +units=m +no_defs"
    )
    to_metric = Transformer.from_crs(
        map_obj.depth_crs, metric_crs, always_xy=True
    )
    affine = map_obj.depth_transform
    center_col = raster.shape[1] // 2
    center_row = raster.shape[0] // 2
    center_x, center_y = affine * (center_col + 0.5, center_row + 0.5)
    next_col_x, next_col_y = affine * (center_col + 1.5, center_row + 0.5)
    next_row_x, next_row_y = affine * (center_col + 0.5, center_row + 1.5)
    center_x_m, center_y_m = to_metric.transform(center_x, center_y)
    next_col_x_m, next_col_y_m = to_metric.transform(next_col_x, next_col_y)
    next_row_x_m, next_row_y_m = to_metric.transform(next_row_x, next_row_y)
    pixel_width_m = np.hypot(
        next_col_x_m - center_x_m, next_col_y_m - center_y_m
    )
    pixel_height_m = np.hypot(
        next_row_x_m - center_x_m, next_row_y_m - center_y_m
    )
    if pixel_width_m <= 0 or pixel_height_m <= 0:
        raise ValueError("Could not determine positive depth-raster pixel dimensions.")

    pixel_diagonal_m = np.hypot(pixel_width_m, pixel_height_m)
    if min_length_m is None:
        min_length_m = max(5 * pixel_diagonal_m, typical_width_m / 2)
    if min_width_change_m is None:
        min_width_change_m = 2 * pixel_diagonal_m

    if background_scale_m is None:
        broad_scale_m = max(3 * pixel_diagonal_m, typical_width_m)
        background_scales_m = sorted(
            {max(3 * pixel_diagonal_m, broad_scale_m / 2), broad_scale_m}
        )
    else:
        background_scales_m = [background_scale_m]

    candidates = np.zeros(raster.shape, dtype=bool)
    width_change = np.zeros(raster.shape, dtype=float)
    for scale_m in background_scales_m:
        sigma = (
            scale_m / pixel_height_m,
            scale_m / pixel_width_m,
        )
        valid_weights = gaussian_filter(valid.astype(float), sigma=sigma)
        smooth_depth = gaussian_filter(
            np.where(valid, depth_m, 0.0), sigma=sigma
        ) / np.maximum(valid_weights, 1e-12)
        smooth_width = gaussian_filter(
            np.where(valid, widths_m, 0.0), sigma=sigma
        ) / np.maximum(valid_weights, 1e-12)
        scale_width_change = np.abs(widths_m - smooth_width)
        required_change = np.maximum(
            min_width_change_m,
            np.abs(smooth_width) * min_width_change_fraction,
        )
        candidates |= (
            valid
            & (depth_m > smooth_depth)
            & (scale_width_change >= required_change)
        )
        width_change = np.maximum(width_change, scale_width_change)

    component_labels, component_count = label(
        candidates, structure=np.ones((3, 3), dtype=np.uint8)
    )
    polygon_metric = gpd.GeoSeries(
        [polygon_wgs84], crs="EPSG:4326"
    ).to_crs(metric_crs).iloc[0]
    rows = []
    centerline_rows = []
    for component_id in range(1, component_count + 1):
        component_mask = component_labels == component_id
        skeleton = thin_binary_mask(component_mask)
        paths = skeleton_paths(skeleton, pixel_width_m, pixel_height_m)
        if not paths:
            continue

        path_seeds = np.zeros(raster.shape, dtype=np.int32)
        for path_id, (path, _) in enumerate(paths, start=1):
            for row, col in path:
                if path_seeds[row, col] == 0:
                    path_seeds[row, col] = path_id
        _, nearest_indices = distance_transform_edt(
            path_seeds == 0,
            sampling=(pixel_height_m, pixel_width_m),
            return_indices=True,
        )
        nearest_path_ids = path_seeds[
            nearest_indices[0], nearest_indices[1]
        ]
        component_widths = 2 * distance_transform_edt(
            component_mask,
            sampling=(pixel_height_m, pixel_width_m),
        )

        for path_id, (path, centerline_length_m) in enumerate(paths, start=1):
            if centerline_length_m < min_length_m:
                continue
            path_array = np.asarray(path, dtype=float)
            path_indices = np.arange(len(path))
            previous = path_array[np.maximum(path_indices - 1, 0)]
            following = path_array[np.minimum(path_indices + 1, len(path) - 1)]
            tangent_x = (following[:, 1] - previous[:, 1]) * pixel_width_m
            tangent_y = -(following[:, 0] - previous[:, 0]) * pixel_height_m
            tangent_length = np.hypot(tangent_x, tangent_y)
            valid_tangents = tangent_length > 0
            if not valid_tangents.any():
                continue
            normal_x = np.zeros_like(tangent_x)
            normal_y = np.zeros_like(tangent_y)
            normal_x[valid_tangents] = (
                -tangent_y[valid_tangents] / tangent_length[valid_tangents]
            )
            normal_y[valid_tangents] = (
                tangent_x[valid_tangents] / tangent_length[valid_tangents]
            )
            sample_distance_m = 2 * pixel_diagonal_m
            sample_rows_plus = (
                path_array[:, 0]
                - normal_y * sample_distance_m / pixel_height_m
            )
            sample_cols_plus = (
                path_array[:, 1]
                + normal_x * sample_distance_m / pixel_width_m
            )
            sample_rows_minus = (
                path_array[:, 0]
                + normal_y * sample_distance_m / pixel_height_m
            )
            sample_cols_minus = (
                path_array[:, 1]
                - normal_x * sample_distance_m / pixel_width_m
            )
            plus_coordinates = np.vstack(
                (sample_rows_plus, sample_cols_plus)
            )
            minus_coordinates = np.vstack(
                (sample_rows_minus, sample_cols_minus)
            )
            plus_depth = map_coordinates(
                np.where(terrain_valid, depth_m, 0.0),
                plus_coordinates,
                order=1,
                mode="constant",
                cval=0.0,
            )
            minus_depth = map_coordinates(
                np.where(terrain_valid, depth_m, 0.0),
                minus_coordinates,
                order=1,
                mode="constant",
                cval=0.0,
            )
            plus_validity = map_coordinates(
                terrain_valid.astype(float),
                plus_coordinates,
                order=1,
                mode="constant",
                cval=0.0,
            )
            minus_validity = map_coordinates(
                terrain_valid.astype(float),
                minus_coordinates,
                order=1,
                mode="constant",
                cval=0.0,
            )
            valid_cross_sections = (
                valid_tangents
                & (plus_validity >= 0.999)
                & (minus_validity >= 0.999)
            )
            if not valid_cross_sections.any():
                continue
            path_depths = depth_m[
                path_array[:, 0].astype(int),
                path_array[:, 1].astype(int),
            ]
            cross_valley_prominence_m = float(
                np.median(
                    np.minimum(
                        path_depths[valid_cross_sections]
                        - plus_depth[valid_cross_sections],
                        path_depths[valid_cross_sections]
                        - minus_depth[valid_cross_sections],
                    )
                )
            )
            if (
                cross_valley_prominence_m
                < minimum_cross_valley_prominence_m
            ):
                continue

            path_widths = np.asarray(
                [component_widths[row, col] for row, col in path]
            )
            median_width_m = float(np.median(path_widths))
            if median_width_m <= 0:
                continue
            if max_width_m is not None and median_width_m > max_width_m:
                continue
            if centerline_length_m / median_width_m < min_aspect_ratio:
                continue

            branch_mask = component_mask & (nearest_path_ids == path_id)
            branch_geometries = [
                shape(geometry_json)
                for geometry_json, value in raster_shapes(
                    branch_mask.astype(np.uint8),
                    mask=branch_mask,
                    transform=map_obj.depth_transform,
                )
                if value == 1
            ]
            if not branch_geometries:
                continue
            branch_metric = gpd.GeoSeries(
                [unary_union(branch_geometries)],
                crs=map_obj.depth_crs,
            ).to_crs(metric_crs).iloc[0]
            branch_metric = branch_metric.intersection(polygon_metric)
            if branch_metric.is_empty:
                continue

            mean_width_change = float(
                np.mean([width_change[row, col] for row, col in path])
            )
            branch_wgs84 = gpd.GeoSeries(
                [branch_metric], crs=metric_crs
            ).to_crs("EPSG:4326").iloc[0]
            valley_id = len(rows) + 1
            centerline_coordinates = [
                affine * (col + 0.5, row + 0.5)
                for row, col in path
            ]
            centerline = gpd.GeoSeries(
                [LineString(centerline_coordinates)],
                crs=map_obj.depth_crs,
            ).to_crs("EPSG:4326").iloc[0]
            rows.append(
                {
                    "valley_id": valley_id,
                    "beam_width_change_m": mean_width_change,
                    "length_m": centerline_length_m,
                    "median_width_m": median_width_m,
                    "cross_valley_prominence_m": cross_valley_prominence_m,
                    "geometry": branch_wgs84,
                }
            )
            centerline_rows.append(
                {"valley_id": valley_id, "geometry": centerline}
            )

    valleys = gpd.GeoDataFrame(
        rows,
        columns=[
            "valley_id",
            "beam_width_change_m",
            "length_m",
            "median_width_m",
            "cross_valley_prominence_m",
            "geometry",
        ],
        geometry="geometry",
        crs="EPSG:4326",
    )
    centerlines = gpd.GeoDataFrame(
        centerline_rows,
        columns=["valley_id", "geometry"],
        geometry="geometry",
        crs="EPSG:4326",
    )
    return valleys, centerlines


def segment_valleys(
    polygon: gpd.GeoDataFrame,
    map_obj: utils.Map,
    min_length_m: float | None = None,
    max_width_m: float | None = None,
    background_scale_m: float | None = None,
    min_width_change_m: float | None = None,
    min_width_change_fraction: float = 0.1,
    min_aspect_ratio: float = 1.75,
) -> gpd.GeoDataFrame:
    """Find deeper corridors whose centerline and swath-width change are significant."""
    valleys, _ = segment_valleys_with_centerlines(
        polygon,
        map_obj,
        min_length_m=min_length_m,
        max_width_m=max_width_m,
        background_scale_m=background_scale_m,
        min_width_change_m=min_width_change_m,
        min_width_change_fraction=min_width_change_fraction,
        min_aspect_ratio=min_aspect_ratio,
    )
    return valleys


def plot_valley_diagnostic(
    polygon: gpd.GeoDataFrame,
    map_obj: utils.Map,
    valleys: gpd.GeoDataFrame,
    output_path: Path,
) -> None:
    """Plot depth raster, original polygon boundary, and detected valley regions."""
    raster = np.asarray(map_obj.depth_raster)
    height, width = raster.shape
    west, south, east, north = array_bounds(
        height, width, map_obj.depth_transform
    )
    polygon_wgs84 = polygon.to_crs("EPSG:4326")
    center_lat = polygon_wgs84.geometry.union_all().centroid.y

    fig, ax = plt.subplots(figsize=(11, 9), constrained_layout=True)
    image = ax.imshow(
        raster,
        extent=(west, east, south, north),
        origin="upper",
        cmap="Blues",
        vmin=-6000,
        vmax=0,
        interpolation="nearest",
    )
    colorbar = fig.colorbar(image, ax=ax, shrink=0.8)
    colorbar.set_label("Bathymetry (m)")
    if not map_obj.land_polygons.empty:
        map_obj.land_polygons.to_crs("EPSG:4326").plot(
            ax=ax, color="#d9cfb8", edgecolor="none", zorder=2
        )
    polygon_wgs84.boundary.plot(
        ax=ax, color="#202020", linewidth=1.2, linestyle="--", zorder=3
    )
    if not valleys.empty:
        valleys.plot(
            ax=ax,
            color="#ff6b35",
            edgecolor="#7a1f00",
            linewidth=0.8,
            alpha=0.75,
            zorder=4,
        )
        for row in valleys.itertuples():
            centroid = row.geometry.centroid
            ax.annotate(
                str(row.valley_id),
                (centroid.x, centroid.y),
                ha="center",
                va="center",
                color="white",
                fontsize=8,
                fontweight="bold",
                zorder=5,
            )

    ax.set_xlim(west, east)
    ax.set_ylim(south, north)
    ax.set_aspect(1 / np.cos(np.deg2rad(center_lat)))
    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.set_title("Bathymetry and candidate valleys")
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

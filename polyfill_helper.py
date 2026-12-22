#! /usr/bin/env python

import sys
import faulthandler
from pathlib import Path
import argparse
import json

import geopandas as gpd


from shapely import Polygon, LineString, Point
from shapely.geometry import box
from shapely.affinity import translate
from shapely.ops import linemerge, substring

from pyproj import CRS, Transformer

import pandas as pd
import numpy as np
from scipy.ndimage import gaussian_filter
from matplotlib import pyplot as plt

from beam import utils
from segment_valleys import (
    plot_valley_diagnostic,
    segment_valleys_with_centerlines,
)

faulthandler.enable(file=sys.stderr, all_threads=True)

def existing_dir(path_str: str) -> str:
    path = Path(path_str)
    if not path.is_dir():
        raise argparse.ArgumentTypeError(f"Directory does not exist: {path_str}")
    return str(path)

def largest_polygon(geom):
    if geom.geom_type == 'MultiPolygon':
        return max(geom.geoms, key=lambda p: p.area)
    return geom


def resample_linestring_keep_vertices(l: LineString, spacing: float) -> LineString:
    coords = list(l.coords)
    new_coords = [coords[0]]

    for (x0, y0), (x1, y1) in zip(coords[:-1], coords[1:]):
        seg_len = np.hypot(x1 - x0, y1 - y0)
        if seg_len == 0:
            continue
        # how many extra points to insert so spacing <= requested spacing
        n_segments = max(int(np.ceil(seg_len / spacing)), 1)
        # skip t=0 since that's the previous point already added
        for i in range(1, n_segments + 1):
            t = i / n_segments
            x = x0 + t * (x1 - x0)
            y = y0 + t * (y1 - y0)
            new_coords.append((x, y))

    return LineString(new_coords) 

def remove_loops(line):
    coords = list(line.coords)
    i = 2
    while i < len(coords) - 1:
        seg_i = LineString([coords[i], coords[i + 1]])
        for j in range(i - 1):
            seg_j = LineString([coords[j], coords[j + 1]])
            inter = seg_i.intersection(seg_j)
            if inter.is_empty:
                continue
            if inter.geom_type == "Point":
                p = inter.coords[0]
            else:                                  # collinear overlap / MultiPoint
                p = min(inter.geoms if hasattr(inter, "geoms") else [inter],
                        key=lambda g: seg_j.project(
                            g if g.geom_type == "Point" else g.interpolate(0))
                        ).coords[0]
            coords = coords[:j + 1] + [p] + coords[i + 1:]
            i = j + 1
            break
        else:
            i += 1
    return LineString(coords)

def iter_segments(geom):
    if geom.geom_type == "LineString":
        coords = list(geom.coords)
        for start, end in zip(coords[:-1], coords[1:]):
            yield start, end
    elif geom.geom_type == "MultiLineString":
        for part in geom.geoms:
            yield from iter_segments(part)

def local_distance(p1, p2):
    return np.hypot(p2[0] - p1[0], p2[1] - p1[1])

def segment_normal(start, end, direction="left"):
    """
    Given a segment from start to end, return the unit vector perpendicular
    to the segment, pointing either 'left' or 'right' relative to the
    direction of travel from start -> end.

    'left' = counter-clockwise 90° rotation of the segment direction
    'right' = clockwise 90° rotation of the segment direction
    """
    x0, y0 = start[:2]
    x1, y1 = end[:2]

    dx, dy = x1 - x0, y1 - y0
    length = np.hypot(dx, dy)
    if length == 0:
        raise ValueError("start and end points are identical; direction is undefined")

    # unit vector along the segment
    ux, uy = dx / length, dy / length

    if direction == "left":
        # rotate 90° counter-clockwise: (x, y) -> (-y, x)
        nx, ny = -uy, ux
    elif direction == "right":
        # rotate 90° clockwise: (x, y) -> (y, -x)
        nx, ny = uy, -ux
    else:
        raise ValueError(f"direction must be 'left' or 'right', got {direction!r}")

    return (nx, ny)

def line_intersection(p1, p2, p3, p4):
    x1, y1 = p1[:2]
    x2, y2 = p2[:2]
    x3, y3 = p3[:2]
    x4, y4 = p4[:2]

    # translate everything relative to p1 to avoid catastrophic cancellation
    # when working with large absolute coordinates (e.g. EPSG:3857 meters)
    ox, oy = x1, y1
    x1, y1 = 0.0, 0.0
    x2, y2 = x2 - ox, y2 - oy
    x3, y3 = x3 - ox, y3 - oy
    x4, y4 = x4 - ox, y4 - oy

    denom = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(denom) < 1e-9:
        return None  # parallel (or coincident) lines

    px = ((x1*y2 - y1*x2) * (x3 - x4) - (x1 - x2) * (x3*y4 - y3*x4)) / denom
    py = ((x1*y2 - y1*x2) * (y3 - y4) - (y1 - y2) * (x3*y4 - y3*x4)) / denom
    return (px + ox, py + oy)


def connect_segments(segments):
    """
    Given a list of (start, end) segment pairs, replace each junction
    (end of segment i, start of segment i+1) with the intersection point
    of the two infinite lines, and return a single connected LineString.
    """
    coords = [segments[0][0]]
    
    for (start1, end1), (start2, end2) in zip(segments[:-1], segments[1:]):
        if local_distance(end1, start2) < 1000:
            pt = ((end1[0] + start2[0]) / 2, (end1[1] + start2[1]) / 2)
        else:
            pt = line_intersection(start1, end1, start2, end2)
        if pt is None:
            # parallel segments -- no unique intersection, fall back
            # to the midpoint of the gap between them
            pt = ((end1[0] + start2[0]) / 2, (end1[1] + start2[1]) / 2)
        coords.append(pt)

    coords.append(segments[-1][1])
    return LineString(coords)

def paired_interpolation(start, end, new_start, new_end, n=10):
    ts = np.linspace(0, 1, n)
    for t in ts:
        p1 = (start[0] + t * (end[0] - start[0]),
              start[1] + t * (end[1] - start[1]))
        p2 = (new_start[0] + t * (new_end[0] - new_start[0]),
              new_start[1] + t * (new_end[1] - new_start[1]))
        yield p1, p2

def connect_swaths(output: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Greedily order line swaths into one path, preserving non-line features."""
    if output.crs is None:
        raise ValueError("Swath output must have a coordinate reference system.")

    line_indices = []
    line_parts = []
    non_line_indices = []
    for index, geometry in enumerate(output.geometry):
        if geometry is None or geometry.is_empty:
            non_line_indices.append(index)
        elif geometry.geom_type == "LineString":
            line_indices.append(index)
            line_parts.append(geometry)
        elif geometry.geom_type == "MultiLineString":
            line_indices.append(index)
            line_parts.extend(geometry.geoms)
        else:
            non_line_indices.append(index)

    if not line_parts:
        raise ValueError("Swath output contains no line geometries to connect.")

    lines = gpd.GeoDataFrame(geometry=line_parts, crs=output.crs)
    metric_crs = lines.estimate_utm_crs()
    if metric_crs is None:
        raise ValueError("Could not estimate a projected CRS for swath ordering.")
    metric_lines = lines.to_crs(metric_crs).geometry
    coordinates = [list(line.coords) for line in metric_lines]

    endpoints = [coords[0] for coords in coordinates] + [
        coords[-1] for coords in coordinates
    ]
    center = np.mean(np.asarray(endpoints), axis=0)
    start_line, start_at_end = max(
        (
            (line_index, at_end)
            for line_index in range(len(coordinates))
            for at_end in (False, True)
        ),
        key=lambda endpoint: np.linalg.norm(
            np.asarray(
                coordinates[endpoint[0]][-1 if endpoint[1] else 0]
            ) - center
        ),
    )

    path_coords = coordinates[start_line]
    if start_at_end:
        path_coords = path_coords[::-1]
    remaining = set(range(len(coordinates))) - {start_line}
    current = np.asarray(path_coords[-1])

    while remaining:
        next_line = min(
            remaining,
            key=lambda index: min(
                np.linalg.norm(np.asarray(coordinates[index][0]) - current),
                np.linalg.norm(np.asarray(coordinates[index][-1]) - current),
            ),
        )
        next_coords = coordinates[next_line]
        if np.linalg.norm(np.asarray(next_coords[-1]) - current) < np.linalg.norm(
            np.asarray(next_coords[0]) - current
        ):
            next_coords = next_coords[::-1]
        path_coords.extend(next_coords)
        current = np.asarray(path_coords[-1])
        remaining.remove(next_line)

    path = gpd.GeoDataFrame(
        geometry=[LineString(path_coords)], crs=metric_crs
    ).to_crs(output.crs)
    geometry_column = output.geometry.name
    path_row = output.iloc[[line_indices[0]]].copy()
    for column in path_row.columns:
        if column != geometry_column:
            path_row[column] = None
    path_row[geometry_column] = path.geometry.iloc[0]

    non_lines = output.iloc[non_line_indices]
    return gpd.GeoDataFrame(
        pd.concat([non_lines, path_row], ignore_index=True), crs=output.crs
    )


def split_line_by_length(line: LineString, max_length: float) -> list[LineString]:
    """Split at every existing vertex and subdivide edges longer than max_length."""
    if max_length <= 0:
        raise ValueError("Maximum segment length must be positive.")
    segments = []
    for start, end in zip(line.coords[:-1], line.coords[1:]):
        edge = LineString([start, end])
        if edge.length == 0:
            continue
        n_segments = max(int(np.ceil(edge.length / max_length)), 1)
        for index in range(n_segments):
            segment = substring(
                edge,
                edge.length * index / n_segments,
                edge.length * (index + 1) / n_segments,
            )
            if segment.geom_type == "LineString" and segment.length > 0:
                segments.append(segment)
    return segments


def cluster_centroids(centroids: np.ndarray, n_clusters: int) -> np.ndarray:
    """Assign points to deterministic k-means clusters."""
    if n_clusters < 1:
        raise ValueError("The number of clusters must be positive.")
    if n_clusters > len(centroids):
        raise ValueError("There must be at least one segment per agent.")

    selected = [0]
    nearest_distances = np.sum((centroids - centroids[0]) ** 2, axis=1)
    while len(selected) < n_clusters:
        nearest_distances[selected] = -1
        next_index = int(np.argmax(nearest_distances))
        selected.append(next_index)
        distances = np.sum((centroids - centroids[next_index]) ** 2, axis=1)
        nearest_distances = np.minimum(nearest_distances, distances)
        nearest_distances[selected] = -1

    centers = centroids[selected].copy()
    labels = None
    for _ in range(100):
        distances = np.sum(
            (centroids[:, np.newaxis, :] - centers[np.newaxis, :, :]) ** 2,
            axis=2,
        )
        new_labels = np.argmin(distances, axis=1)
        for cluster_index in range(n_clusters):
            members = centroids[new_labels == cluster_index]
            if len(members):
                centers[cluster_index] = members.mean(axis=0)
            else:
                nearest_cluster_distances = distances[
                    np.arange(len(centroids)), new_labels
                ]
                centers[cluster_index] = centroids[
                    int(np.argmax(nearest_cluster_distances))
                ]
        if labels is not None and np.array_equal(labels, new_labels):
            labels = new_labels
            break
        labels = new_labels

    counts = np.bincount(labels, minlength=n_clusters)
    for cluster_index in np.flatnonzero(counts == 0):
        distances = np.sum(
            (centroids - centers[labels]) ** 2,
            axis=1,
        )
        movable = np.flatnonzero(counts[labels] > 1)
        if not len(movable):
            raise ValueError("Could not assign at least one segment to each agent.")
        point_index = movable[int(np.argmax(distances[movable]))]
        counts[labels[point_index]] -= 1
        labels[point_index] = cluster_index
        counts[cluster_index] += 1

    return labels




def generate_contour_fill(polygon, m, transformer_localtowgs):
    """Generate contour-based plans and swaths within the remaining area."""
    data = m.depth_raster
    top, left = 0, 0
    bottom, right = m.depth_raster.shape
    top_coord, left_coord = m.coords_of(0, 0)
    bottom_coord, right_coord = m.coords_of(m.depth_raster.shape[1]-1, m.depth_raster.shape[0]-1)
    nrows, ncols = data.shape
    x = np.linspace(left_coord, right_coord, ncols)
    y = np.linspace(bottom_coord, top_coord, nrows)
    X, Y = np.meshgrid(x, y)
    smoothed = gaussian_filter(data, sigma=9)

    levels = np.arange(-6000, 0, 25)

    # Matplotlib’s contour expects “height” data, so we invert sign for depth if needed
    cs = plt.contour(X, Y[::-1], smoothed, levels=levels, colors='black', linewidths=0.5)

    contours = cs
    lines = []
    lvl = []

    for level, segs in zip(contours.levels, contours.allsegs):
        for seg in segs:
            v = seg  # Nx2 array of (x, y) coordinates
            if len(v) > 2:
                lines.append(LineString(v))
                lvl.append(level)

    contours_gpd = gpd.GeoDataFrame(
        {"level": lvl, "geometry": lines},
        crs="EPSG:4326"
    )

    polygon2 = gpd.GeoDataFrame(geometry = polygon.to_crs(epsg=3857).buffer(2500), crs = "EPSG:3857")
    contours_gpd = gpd.overlay(contours_gpd, polygon2.to_crs("EPSG:4326"), "intersection")
    if contours_gpd.empty:
        raise ValueError(
            "No contour lines intersect the remaining polygon; "
            "cannot generate contour fill."
        )

    cbl = contours_gpd.to_crs("EPSG:3857").length.sort_values()[::-1]


    lines = contours_gpd.loc[[cbl.index[0]]].explode(index_parts = True)
    longest_ind = lines.to_crs("EPSG:3857").length.sort_values()[::-1].index[0]

    initial_line = lines.loc[[longest_ind]].to_crs(epsg=3857)
    initial_line['geometry'] = initial_line.geometry.simplify(tolerance=2000, preserve_topology=True)

    swath = m.simple_survey_line(initial_line)
    swath = swath.to_crs("EPSG:3857")
    swath['geometry'] = swath.simplify(2000)
    swath = swath.to_crs("EPSG:4326")

    initial_resampled = gpd.GeoDataFrame(geometry = [resample_linestring_keep_vertices(initial_line.geometry.iloc[0], 10000)], crs = initial_line.crs).to_crs("EPSG:4326")

    # joined_line = []
    # for c1, c2 in zip(new_segments[:-1], new_segments[1:]):
    #     joined_line.append(c1[0])
    #     joined_line.append(c1[1])
    #     joined_line.append(c2[0])
    # joined_line.append(c2[1])
    # joined_line = gpd.GeoDataFrame(geometry = [LineString(joined_line)], crs = "EPSG:3857")
    # joined_line_simplified = joined_line.copy()
    # joined_line_simplified['geometry'] = joined_line_simplified.simplify(7500)

    # options_ls = gpd.GeoDataFrame(geometry = options_ls, crs = "EPSG:3857")
    desired_overlap = 0.15
    ev = 1-desired_overlap

    alternatives = np.linspace(0.25*ev, 0.75*ev, 7)

    plans = [initial_resampled]
    swaths = [swath]
    options_ls = []
    for direction in ["left", "right"]:
        current_plan = initial_resampled
        current_swath = swath
        acc = 0
        prev_remaining_area = 1.0
        while acc < 25:
            print(direction, acc, file = sys.stderr)
            new_segments = []
            count = 0
            for ((_, row), (_, row_wgs84))in zip(current_plan.to_crs("EPSG:3857").iterrows(), current_plan.iterrows()):
                for ((start, end), (start_wgs_84, end_wgs84)) in zip(iter_segments(row.geometry), iter_segments(row_wgs84.geometry)):
                    count += 1
            print(f"Processing {count} segments", file=sys.stderr)
            if count > 200:
                break
            for ((_, row), (_, row_wgs84))in zip(current_plan.to_crs("EPSG:3857").iterrows(), current_plan.iterrows()):
                for ((start, end), (start_wgs_84, end_wgs84)) in zip(iter_segments(row.geometry), iter_segments(row_wgs84.geometry)):
                    segment = [start, end]
                    normal = segment_normal(start, end, direction)
                    midpoint = Point((end_wgs84[0] - start_wgs_84[0])/2 + start_wgs_84[0],(end_wgs84[1] - start_wgs_84[1])/2 + start_wgs_84[1])

                    tp = Point((end_wgs84[0] - start_wgs_84[0])/2 + start_wgs_84[0],(end_wgs84[1] - start_wgs_84[1])/2 + start_wgs_84[1])
                    width = m.width_at(tp)
                    p1_samples = list(
                        paired_interpolation(start, end, start, end, n=10)
                    )
                    p1_coords = np.asarray([p1 for p1, _ in p1_samples])
                    p1_lon, p1_lat = transformer_localtowgs.transform(
                        p1_coords[:, 0], p1_coords[:, 1]
                    )
                    p1_widths = m.widths_at(np.column_stack((p1_lon, p1_lat)))

                    candidate_segments = []
                    candidate_samples = []
                    p2_coords = []
                    for alternative_start, alternative_end in zip(alternatives, alternatives):
                        new_start = (start[0] + normal[0]*alternative_start*2*width, start[1] + normal[1]*alternative_start*2*width)
                        new_end = (end[0] + normal[0]*alternative_end*2*width, end[1] + normal[1]*alternative_end*2*width)
                        samples = list(
                            paired_interpolation(
                                start, end, new_start, new_end, n=10
                            )
                        )
                        candidate_segments.append((new_start, new_end))
                        candidate_samples.append(samples)
                        p2_coords.extend(p2 for _, p2 in samples)

                    p2_coords = np.asarray(p2_coords)
                    p2_lon, p2_lat = transformer_localtowgs.transform(
                        p2_coords[:, 0], p2_coords[:, 1]
                    )
                    p2_widths = m.widths_at(np.column_stack((p2_lon, p2_lat)))

                    scores = []
                    new_segs = []
                    for candidate_index, (new_seg, samples) in enumerate(
                        zip(candidate_segments, candidate_samples)
                    ):
                        overlaps = []
                        start_index = candidate_index * len(p1_samples)
                        candidate_widths = p2_widths[
                            start_index : start_index + len(p1_samples)
                        ]
                        for (p1, p2), p1_width, p2_width in zip(
                            samples, p1_widths, candidate_widths
                        ):
                            if p2_width <= 0:
                                continue
                            overlaps.append((p1_width/2 + p2_width/2 - local_distance(p2, p1))/ p2_width)
                        new_segs.append(new_seg)
                        scores.append(np.linalg.norm(np.asarray(overlaps) - 0.15))
                    best_i = np.argmin(scores)
                    best_new_seg = new_segs[best_i]
                    new_segments.append((transformer_localtowgs.transform(best_new_seg[0][0], best_new_seg[0][1]) , transformer_localtowgs.transform(best_new_seg[1][0], best_new_seg[1][1])))
            connected_new_segments = connect_segments(new_segments)
            connected_new_segments = remove_loops(connected_new_segments)
            current_plan = gpd.GeoDataFrame(geometry = [connected_new_segments], crs = "EPSG:4326").to_crs("EPSG:3857")

            fixed_line = gpd.GeoDataFrame(geometry = [current_plan.union_all()], crs = current_plan.crs).explode()
            fixed_line = fixed_line.loc[~fixed_line.is_ring]
            try:
                current_plan['geometry'] =  gpd.GeoDataFrame(geometry = [linemerge(fixed_line.union_all())], crs = current_plan.crs)
            except:
                current_plan['geometry'] =  gpd.GeoDataFrame(geometry = [fixed_line.union_all()], crs = current_plan.crs)
            current_swath = m.simple_survey_line(current_plan)
            current_plan = current_plan.to_crs("EPSG:4326")
            plans.append(current_plan)
            swaths.append(current_swath.to_crs("EPSG:4326"))
            acc += 1
            cds = gpd.GeoDataFrame( pd.concat(swaths))
            remaining_area = gpd.overlay(
                polygon.to_crs("EPSG:3857"),
                cds.to_crs("EPSG:3857"),
                "difference",
            )
            total_area = polygon.to_crs("EPSG:3857").geometry.area.sum()
            new_remaining = remaining_area.geometry.area.sum() / total_area
            if prev_remaining_area - new_remaining < 0.001:
                prev_remaining_area = new_remaining
                break
            prev_remaining_area = new_remaining
    cut_down_plans = []
    cut_down_swaths = []
    for plan in plans: 
        pruned_plan = gpd.overlay(plan.to_crs("EPSG:3857"), polygon.to_crs("EPSG:3857"), "intersection")
        if not pruned_plan.empty:
            pruned_plan = gpd.GeoDataFrame(
                geometry=[pruned_plan.geometry.union_all()],
                crs="EPSG:3857",
            )
        if pruned_plan.to_crs("EPSG:3857").length.sum() > 10:
            cut_down_plans.append(pruned_plan)
            cut_down_swaths.append(m.simple_survey_line(pruned_plan.to_crs("EPSG:3857")))

    if not cut_down_plans:
        return (
            gpd.GeoDataFrame(geometry=[], crs="EPSG:3857"),
            gpd.GeoDataFrame(geometry=[], crs="EPSG:4326"),
        )

    cds = gpd.GeoDataFrame( pd.concat(cut_down_swaths))
    cds = cds.explode()
    cdp = gpd.GeoDataFrame( pd.concat(cut_down_plans))
    cdp = cdp.explode()
    return cdp, cds


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Helper for gapfiller")
    parser.add_argument("--polygon", type=str, default = None, help="Polygon file (GeoJSON)")
    parser.add_argument("--tmpdir", type=str, default="/tmp", help="Temporary directory for intermediate files. Default: /tmp")
    parser.add_argument("--keep-tmp", action="store_true", help="Keep temporary files after execution. Default: False")
    parser.add_argument(
        "--gebco-dir",
        type=existing_dir,
        default="gebco_raster/",
        help="Path to folder containing the GEBCO dataset (must exist). Default: gebco_raster/",
    )
    parser.add_argument(
        "--extinction",
        type=str,
        default="EM302nautilus.txt",
        help="Extinction curve filename or comma-separated extinction curve. Default: EM302nautilus.txt\nExample: --extinction EM302nautilus.txt or --extinction 0.0 5.6,1608.0 6.6,3000.0 3.133,4000.0 2.205,5000.0 1.644,6000.0 1.198, ..."
    )
    parser.add_argument("--swath", action="store_true", help="Emit swath in addition to centerline.", default=False)
    parser.add_argument(
        "--n-agents",
        type=int,
        default=1,
        help="Number of agents. Segment length is controlled by --max-segment-length-km.",
    )
    parser.add_argument(
        "--max-segment-length-km",
        type=float,
        default=25.0,
        help="Maximum multi-agent route segment length in kilometers. Default: 25.",
    )
    parser.add_argument(
        "--valley-output",
        type=Path,
        help=(
            "Write the original polygon and detected valley paths to this GeoJSON file. "
            "Default physical thresholds derive from raster resolution and beam width."
        ),
    )
    parser.add_argument(
        "--valleys-only",
        action="store_true",
        help="Write the valley diagnostic and exit before generating swaths.",
    )
    parser.add_argument(
        "--valley-image",
        type=Path,
        help="Save a bathymetry map overlay with the input polygon and numbered valleys.",
    )
    parser.add_argument("--unmapped_file", type=str, help="Path to output unmapped raster file")
    args = parser.parse_args()
    if args.n_agents < 1:
        parser.error("--n-agents must be at least 1.")
    if args.max_segment_length_km <= 0:
        parser.error("--max-segment-length-km must be greater than 0.")
    if args.valleys_only and args.valley_output is None:
        parser.error("--valleys-only requires --valley-output.")
    if args.valley_image is not None and args.valley_output is None:
        parser.error("--valley-image requires --valley-output.")

    transformer_localtowgs = Transformer.from_crs("EPSG:3857", "EPSG:4326", always_xy=True)

    polygon_file = args.polygon

    swath = args.swath

    if polygon_file is not None:
        polygon = gpd.read_file(polygon_file)
    else:
        geojson = json.load(sys.stdin)
        if geojson.get("type") == "FeatureCollection":
            features = geojson["features"]
        elif geojson.get("type") == "Feature":
            features = [geojson]
        else:
            raise ValueError("Standard input must contain a GeoJSON Feature or FeatureCollection.")
        polygon = gpd.GeoDataFrame.from_features(features, crs="EPSG:4326")

    centroid = polygon.centroid
    lon, lat = centroid.x, centroid.y

    aeqd_crs = CRS.from_proj4(
        f"+proj=aeqd +lat_0={lat} +lon_0={lon} +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
    )

    m = utils.Map(
        polygon.envelope,
        args.gebco_dir,
        extinction_file=args.extinction,
        unmapped_raster_path=args.unmapped_file,
        n_agents=1,
    )

    valleys, valley_centerlines = segment_valleys_with_centerlines(polygon, m)
    if args.valley_output is not None:
        original_features = polygon.to_crs("EPSG:4326").copy()
        original_features["category"] = "original_polygon"
        original_features["valley_id"] = pd.Series(
            pd.NA, index=original_features.index, dtype="Int64"
        )
        valley_features = valleys.copy()
        valley_features["valley_id"] = valley_features["valley_id"].astype("Int64")
        valley_features["category"] = "valley"
        original_features["beam_width_change_m"] = np.nan
        original_features["length_m"] = np.nan
        diagnostic = gpd.GeoDataFrame(
            pd.concat(
                [original_features, valley_features],
                ignore_index=True,
            ),
            crs="EPSG:4326",
        )
        diagnostic.to_file(args.valley_output, driver="GeoJSON")
        if args.valley_image is not None:
            plot_valley_diagnostic(
                polygon,
                m,
                valleys,
                args.valley_image,
            )
        print(
            f"Wrote {len(valleys)} valleys and the input polygon to "
            f"{args.valley_output}"
            + (
                f" and the map overlay to {args.valley_image}"
                if args.valley_image is not None
                else ""
            ),
            file=sys.stderr,
        )
        if args.valleys_only:
            sys.exit(0)

    valley_plans = valley_centerlines[["geometry"]].copy()
    valley_swaths = gpd.GeoDataFrame(
        geometry=[],
        crs="EPSG:4326",
    )
    contour_polygon = polygon.copy()
    if not valley_plans.empty:
        valley_swaths = m.simple_survey_line(
            valley_plans.to_crs("EPSG:3857")
        )
        polygon_metric = polygon.to_crs("EPSG:3857").geometry.union_all()
        valley_swath_metric = (
            valley_swaths.to_crs("EPSG:3857").geometry.union_all()
            .intersection(polygon_metric)
        )
        if valley_swath_metric.is_empty:
            raise ValueError("Detected valley centerlines produced no in-polygon swath.")
        valley_swaths = gpd.GeoDataFrame(
            geometry=[valley_swath_metric],
            crs="EPSG:3857",
        ).to_crs("EPSG:4326")
        remaining_geometry = polygon_metric.difference(
            valley_swath_metric
        )
        contour_polygon = gpd.GeoDataFrame(
            geometry=[remaining_geometry],
            crs="EPSG:3857",
        ).explode(index_parts=False)
        contour_polygon = contour_polygon.loc[
            contour_polygon.geometry.geom_type == "Polygon"
        ].to_crs("EPSG:4326").reset_index(drop=True)

    if contour_polygon.empty:
        cdp = gpd.GeoDataFrame(geometry=[], crs="EPSG:3857")
        cds = gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")
    else:
        cdp, cds = generate_contour_fill(
            contour_polygon,
            m,
            transformer_localtowgs,
        )
    if not valley_plans.empty:
        cdp = gpd.GeoDataFrame(
            pd.concat(
                [cdp, valley_plans.to_crs(cdp.crs)],
                ignore_index=True,
            ),
            crs=cdp.crs,
        )
    if not valley_swaths.empty:
        cds = gpd.GeoDataFrame(
            pd.concat(
                [cds, valley_swaths.to_crs(cds.crs)],
                ignore_index=True,
            ),
            crs=cds.crs,
        )

    if args.n_agents == 1:
        agent_plans = [cdp.to_crs(utils.wgs84)]
        agent_swaths = [cds.to_crs(utils.wgs84)]
    else:
        plans_metric = cdp.to_crs(aeqd_crs)
        total_length = plans_metric.geometry.length.sum()
        if total_length < args.n_agents:
            raise ValueError(
                "The planned route is too short to create one segment per agent."
            )
        segment_length = min(
            args.max_segment_length_km * 1000, total_length / args.n_agents
        )
        segments = [
            segment
            for geometry in plans_metric.geometry
            for segment in split_line_by_length(geometry, segment_length)
        ]
        if len(segments) < args.n_agents:
            raise ValueError("There must be at least one route segment per agent.")

        segment_centroids = np.asarray(
            [[segment.centroid.x, segment.centroid.y] for segment in segments]
        )
        labels = cluster_centroids(segment_centroids, args.n_agents)
        agent_plans = []
        agent_swaths = []
        for agent_index in range(args.n_agents):
            agent_plan = gpd.GeoDataFrame(
                geometry=[
                    segments[index]
                    for index, label in enumerate(labels)
                    if label == agent_index
                ],
                crs=aeqd_crs,
            ).to_crs(utils.wgs84)
            agent_plans.append(agent_plan)
            agent_swaths.append(
                gpd.GeoDataFrame(
                    pd.concat(
                        [
                            m.simple_survey_line(
                                gpd.GeoDataFrame(
                                    geometry=[line], crs=utils.wgs84
                                ).to_crs("EPSG:3857"),
                                width_multiplier=1.0,
                            )
                            for line in agent_plan.geometry
                        ],
                        ignore_index=True,
                    ),
                    crs=utils.wgs84,
                )
            )

    all_agent_outputs = []
    for agent_index, (agent_plan, agent_swath) in enumerate(
        zip(agent_plans, agent_swaths), start=1
    ):
        output = gpd.GeoDataFrame(
            pd.concat([agent_plan, agent_swath], ignore_index=True),
            crs=utils.wgs84,
        )
        output["layer"] = "original_swath"
        connected_output = connect_swaths(output)
        connected_output.loc[
            connected_output.geometry.geom_type == "LineString", "layer"
        ] = "connected_path"
        connected_path = connected_output.loc[
            connected_output.geometry.geom_type == "LineString"
        ]
        connected_path_m = connected_path.to_crs("EPSG:3857")
        full_path_swath = m.simple_survey_line(
            connected_path_m,
            width_multiplier=1.0,
            dissolve=False,
        ).to_crs(connected_output.crs)
        full_path_swath["layer"] = "connected_swath_piece"
        dissolved_full_path_swath = gpd.GeoDataFrame(
            geometry=[full_path_swath.geometry.union_all()],
            crs=full_path_swath.crs,
        )
        dissolved_full_path_swath["layer"] = "connected_swath_union"
        connected_output = gpd.GeoDataFrame(
            pd.concat(
                [connected_output, full_path_swath, dissolved_full_path_swath],
                ignore_index=True,
            ),
            crs=connected_output.crs,
        )
        connected_output["agent_id"] = agent_index
        all_agent_outputs.append(connected_output)

    print(
        gpd.GeoDataFrame(
            pd.concat(all_agent_outputs, ignore_index=True),
            crs=all_agent_outputs[0].crs,
        ).to_json()
    )
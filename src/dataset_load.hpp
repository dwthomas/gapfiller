#pragma once

#include <gdal_priv.h>
#include <ogrsf_frmts.h>
#include <string>
#include <tuple>
#include <vector>

std::tuple<std::vector<OGRPolygon *>, std::vector<double>, GDALDataset *>
load_unmapped(const std::string &unmapped_file);
std::tuple<std::vector<OGRPoint *>, std::vector<double>, GDALDataset *>
load_unmapped_points(const std::string &unmapped_points_file);
std::tuple<std::vector<OGRLineString *>, std::vector<double>, GDALDataset *>
load_unmapped_lines(const std::string &unmapped_lines_file);
std::tuple<std::vector<OGRPolygon *>, GDALDataset *>
load_land(const std::string &land_file);
std::tuple<std::vector<OGRPoint>, OGRLineString *, OGRSpatialReference>
load_plan(const std::string &plan_file);

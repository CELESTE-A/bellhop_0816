#pragma once
#include <vector>
#include "vec3.h"

int findClosestIndex(const std::vector<double>& vec, double value);
std::vector<Vec3> getNeighbors(const Vec3& idx, const Grid3D& grid);
double heuristic3D(const Vec3& a, const Vec3& b,
                   const std::vector<double>& xv,
                   const std::vector<double>& yv,
                   const std::vector<double>& zv);


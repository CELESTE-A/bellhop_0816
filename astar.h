#pragma once
#include <vector>
#include <array>
#include "vec3.h"

struct PathResult {
    std::vector<Vec3> path;
    std::vector<double> velocities;
};

PathResult AStar3D(const Vec3& start_idx, const Vec3& goal_idx,
                   const std::vector<std::vector<std::vector<double>>>& ASI,
                   const std::vector<double>& xv, const std::vector<double>& yv, const std::vector<double>& zv,
                   double w_ASI, double w_sphere, double V_uuv, double dt, int max_nodes,
                   const std::vector<double>& costMap, double move_dist,
                   double z_safe, double z_crush, double V0, double V_max, double R_min,
                   const std::vector<double>& V_ocean_x, const std::vector<double>& V_ocean_y,
                   const std::vector<std::array<double,3>>& targets,
                   double resolution_x, double resolution_y, double resolution_z);


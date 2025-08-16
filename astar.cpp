#include "astar.h"
#include "utils.h"
#include <cmath>
#include <algorithm>
#include <limits>

static PathResult reconstructPath(const std::vector<int>& parent, const Vec3& cur, const Grid3D& grid, const std::vector<double>& velocity){
    std::vector<Vec3> rev;
    std::vector<double> velRev;
    int idx = grid.index(cur.x,cur.y,cur.z);
    rev.push_back(cur);
    velRev.push_back(velocity[idx]);
    while(parent[idx] != -1){
        idx = parent[idx];
        int k = idx % grid.nz;
        int j = (idx / grid.nz) % grid.ny;
        int i = idx / (grid.ny * grid.nz);
        rev.push_back({i,j,k});
        velRev.push_back(velocity[idx]);
    }
    std::reverse(rev.begin(), rev.end());
    std::reverse(velRev.begin(), velRev.end());
    return {rev, velRev};
}

PathResult AStar3D(const Vec3& start_idx, const Vec3& goal_idx,
                   const std::vector<std::vector<std::vector<double>>>& ASI,
                   const std::vector<double>& xv, const std::vector<double>& yv, const std::vector<double>& zv,
                   double w_ASI, double w_sphere, double V_uuv, double dt, int max_nodes,
                   const std::vector<double>& costMap, double move_dist,
                   double z_safe, double z_crush, double V0, double V_max, double R_min,
                   const std::vector<double>& V_ocean_x, const std::vector<double>& V_ocean_y,
                   const std::vector<std::array<double,3>>& targets,
                   double resolution_x, double resolution_y, double resolution_z){
    Grid3D grid{(int)xv.size(), (int)yv.size(), (int)zv.size()};
    int N = grid.nx * grid.ny * grid.nz;
    std::vector<char> openSet(N,false), closedSet(N,false);
    std::vector<double> gScore(N, std::numeric_limits<double>::infinity());
    std::vector<double> fScore(N, std::numeric_limits<double>::infinity());
    std::vector<int> parent(N, -1);
    std::vector<double> velocity(N,0.0);

    auto id = [&](const Vec3& v){ return grid.index(v.x,v.y,v.z); };

    gScore[id(start_idx)] = 0.0;
    fScore[id(start_idx)] = heuristic3D(start_idx, goal_idx, xv, yv, zv);
    openSet[id(start_idx)] = true;

    double R_sense = V_uuv * dt;
    int nodes=0;
    while(true){
        nodes++;
        if(nodes > max_nodes) return {};
        double bestF = std::numeric_limits<double>::infinity();
        int bestIdx=-1; Vec3 cur{0,0,0};
        for(int i=0;i<N;i++) if(openSet[i] && fScore[i] < bestF){ bestF=fScore[i]; bestIdx=i; }
        if(bestIdx==-1) return {};
        cur.z = bestIdx % grid.nz;
        int tmp = bestIdx / grid.nz;
        cur.y = tmp % grid.ny;
        cur.x = tmp / grid.ny;
        if(cur.x==goal_idx.x && cur.y==goal_idx.y && cur.z==goal_idx.z){
            return reconstructPath(parent, cur, grid, velocity);
        }
        openSet[bestIdx]=false;
        closedSet[bestIdx]=true;
        for(const Vec3& nb : getNeighbors(cur, grid)){
            int ni = id(nb);
            if(closedSet[ni]) continue;
            double depth = zv[nb.z];
            if(depth >= z_safe || depth <= z_crush) continue;
            double move_dx = xv[nb.x]-xv[cur.x];
            double move_dy = yv[nb.y]-yv[cur.y];
            double move_dist_xy = std::hypot(move_dx, move_dy);
            double curVx = V_ocean_x[ni];
            double curVy = V_ocean_y[ni];
            double ocean_speed = std::hypot(curVx, curVy);
            double phi = 0.0;
            if(move_dist_xy >= 1e-3){
                double move_dirx = move_dx / move_dist_xy;
                double move_diry = move_dy / move_dist_xy;
                double ocean_dirx=0, ocean_diry=0;
                if(ocean_speed > 1e-9){ ocean_dirx=curVx/ocean_speed; ocean_diry=curVy/ocean_speed; }
                double dotp = move_dirx*ocean_dirx + move_diry*ocean_diry;
                dotp = std::clamp(dotp, -1.0, 1.0);
                phi = std::acos(dotp);
            }
            std::array<double,3> nbn = {nb.x*resolution_x, nb.y*resolution_y, -nb.z*resolution_z};
            double minDist = std::numeric_limits<double>::infinity();
            for(const auto& t : targets){
                double dx = nbn[0]-t[0];
                double dy = nbn[1]-t[1];
                double dz = nbn[2]-t[2];
                double d = std::sqrt(dx*dx+dy*dy+dz*dz);
                if(d < minDist) minDist = d;
            }
            double v = 10.0 * std::pow(minDist/1000.0, 1/0.75);
            double V_effective = V0*std::cos(phi) + std::sqrt(std::max(0.0, (V0*std::sin(phi))*(V0*std::sin(phi)) - ocean_speed*ocean_speed));
            if(V_effective <= 0 || V_effective > V_max) continue;
            double pos_cur[3] = {xv[cur.x], yv[cur.y], zv[cur.z]};
            double pos_nb[3] = {xv[nb.x], yv[nb.y], zv[nb.z]};
            double d_move = std::sqrt(std::pow(pos_nb[0]-pos_cur[0],2)+
                                       std::pow(pos_nb[1]-pos_cur[1],2)+
                                       std::pow(pos_nb[2]-pos_cur[2],2))/v;
            double tentative_g = gScore[bestIdx] + 3.8*d_move + costMap[ni]*move_dist
                                 + w_ASI * ASI[nb.x][nb.y][nb.z];
            double h_nb = heuristic3D(nb, goal_idx, xv, yv, zv);
            if(tentative_g < gScore[ni]){
                parent[ni] = bestIdx;
                gScore[ni] = tentative_g;
                fScore[ni] = tentative_g + h_nb;
                openSet[ni] = true;
                velocity[ni] = v;
            }
        }
    }
}


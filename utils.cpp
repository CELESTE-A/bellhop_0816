#include "utils.h"
#include <cmath>
#include <limits>

int findClosestIndex(const std::vector<double>& vec, double value){
    double bestDiff = std::numeric_limits<double>::infinity();
    int bestIdx = 0;
    for(size_t i=0;i<vec.size();++i){
        double diff = std::fabs(vec[i]-value);
        if(diff < bestDiff){ bestDiff = diff; bestIdx = static_cast<int>(i); }
    }
    return bestIdx;
}

std::vector<Vec3> getNeighbors(const Vec3& idx, const Grid3D& grid){
    std::vector<Vec3> res;
    for(int dx=-1; dx<=1; ++dx)
        for(int dy=-1; dy<=1; ++dy)
            for(int dz=-1; dz<=1; ++dz){
                if(dx==0 && dy==0 && dz==0) continue;
                int ni=idx.x+dx, nj=idx.y+dy, nk=idx.z+dz;
                if(ni>=0 && ni<grid.nx && nj>=0 && nj<grid.ny && nk>=0 && nk<grid.nz)
                    res.push_back({ni,nj,nk});
            }
    return res;
}

double heuristic3D(const Vec3& a, const Vec3& b,
                   const std::vector<double>& xv,
                   const std::vector<double>& yv,
                   const std::vector<double>& zv){
    double dx = xv[a.x] - xv[b.x];
    double dy = yv[a.y] - yv[b.y];
    double dz = zv[a.z] - zv[b.z];
    return std::sqrt(dx*dx + dy*dy + dz*dz);
}


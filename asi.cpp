#include "asi.h"
#include "vec3.h"
#include <algorithm>
#include <cmath>
#include <limits>

void computeASIField(const std::vector<double>& xv,
                     const std::vector<double>& yv,
                     const std::vector<double>& zv,
                     std::vector<std::vector<std::vector<double>>>& ASI){
    Grid3D grid{(int)xv.size(), (int)yv.size(), (int)zv.size()};
    ASI.assign(grid.nx, std::vector<std::vector<double>>(grid.ny, std::vector<double>(grid.nz, 0.0)));
    double mn = std::numeric_limits<double>::infinity();
    double mx = -std::numeric_limits<double>::infinity();
    for(int i=0;i<grid.nx;i++){
        for(int j=0;j<grid.ny;j++){
            for(int k=0;k<grid.nz;k++){
                double depth = -zv[k];
                double x_rel = std::pow((xv[i] - (xv.back()-xv.front())/2.0),2) /
                               std::pow((xv.back()-xv.front())/4.0,2);
                double y_rel = std::pow((yv[j] - (yv.back()-yv.front())/2.0),2) /
                               std::pow((yv.back()-yv.front())/4.0,2);
                double noise_term = std::exp(-(x_rel + y_rel));
                double refl_term = std::exp(-std::pow(depth-50.0,2)/800.0);
                double sound_speed_term = std::pow(0.5*(depth/100.0) - 1.0,2) + 0.5;
                double val = 100*noise_term + 50*refl_term + 20*sound_speed_term;
                ASI[i][j][k] = val;
                if(val < mn) mn = val;
                if(val > mx) mx = val;
            }
        }
    }
    double range = mx - mn;
    for(int i=0;i<grid.nx;i++)
        for(int j=0;j<grid.ny;j++)
            for(int k=0;k<grid.nz;k++)
                ASI[i][j][k] = (ASI[i][j][k] - mn) / range;
}


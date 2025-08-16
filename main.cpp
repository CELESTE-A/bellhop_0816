#include <iostream>
#include <vector>
#include <array>
#include <random>
#include <cmath>
#include "vec3.h"
#include "utils.h"
#include "asi.h"
#include "astar.h"

int main(){
    double V0=2, V_max=4, R_min=10, z_safe=-10, z_crush=-250;
    int nx=200, ny=200, nz=20;
    double x_min=0,x_max=4000,y_min=0,y_max=4000,z_min=-500,z_max=0;
    std::vector<double> xv(nx), yv(ny), zv(nz);
    for(int i=0;i<nx;i++) xv[i]=x_min + (x_max-x_min)*i/(nx-1);
    for(int j=0;j<ny;j++) yv[j]=y_min + (y_max-y_min)*j/(ny-1);
    for(int k=0;k<nz;k++) zv[k]=z_min + (z_max-z_min)*k/(nz-1);

    Vec3 start_idx{findClosestIndex(xv,100), findClosestIndex(yv,50), findClosestIndex(zv,-20)};
    Vec3 goal_idx{findClosestIndex(xv,3000), findClosestIndex(yv,4000), findClosestIndex(zv,-200)};

    std::vector<std::vector<std::vector<double>>> ASI;
    computeASIField(xv,yv,zv,ASI);

    std::vector<std::array<double,3>> enemy_known = {
        {500,500,-30},{2000,3000,-20},{3000,3300,-100}
    };
    Grid3D grid{nx,ny,nz};
    for(const auto& e: enemy_known){
        for(int i=0;i<nx;i++) for(int j=0;j<ny;j++) for(int k=0;k<nz;k++){
            double dx=xv[i]-e[0], dy=yv[j]-e[1], dz=zv[k]-e[2];
            double dist=std::sqrt(dx*dx+dy*dy+dz*dz);
            double sigma=300/2.0;
            ASI[i][j][k] += 50*std::exp(-0.5*(dist/sigma)*(dist/sigma));
        }
    }

    std::vector<double> costMap(nx*ny*nz,0.0);
    std::mt19937 rng(123);
    std::uniform_real_distribution<double> dist(-1.0,1.0);
    std::vector<double> V_ocean_x(nx*ny*nz), V_ocean_y(nx*ny*nz);
    for(double& v:V_ocean_x) v=dist(rng);
    for(double& v:V_ocean_y) v=dist(rng);

    std::vector<std::array<double,3>> unknown = {
        {600,400,-40}, {1000,1200,-30}, {2000,2000,-100}, {2000,3000,-100},
        {2500,3000,-100}, {2700,3500,-100}, {2700,2300,-100}
    };
    std::vector<std::array<double,3>> allTargets = enemy_known;
    allTargets.insert(allTargets.end(), unknown.begin(), unknown.end());

    double resolution_x=(x_max-x_min)/(nx-1);
    double resolution_y=(y_max-y_min)/(ny-1);
    double resolution_z=(z_max-z_min)/(nz-1);

    auto result = AStar3D(start_idx, goal_idx, ASI, xv, yv, zv, 10.0,5.0,3.0,20.0,1000000,
                          costMap,50,z_safe,z_crush,V0,V_max,R_min,
                          V_ocean_x,V_ocean_y,allTargets,
                          resolution_x,resolution_y,resolution_z);
    if(result.path.empty()){
        std::cerr << "Path not found" << std::endl;
        return 1;
    }
    std::cout << "Path length: " << result.path.size() << std::endl;
    for(size_t i=0;i<result.path.size(); ++i){
        const Vec3& p = result.path[i];
        std::cout << i << ": " << p.x << "," << p.y << "," << p.z
                  << " v=" << result.velocities[i] << std::endl;
    }
    return 0;
}


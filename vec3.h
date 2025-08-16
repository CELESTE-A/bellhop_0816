#pragma once

struct Vec3 { int x,y,z; };

struct Grid3D {
    int nx, ny, nz;
    inline int index(int i,int j,int k) const { return (i*ny + j)*nz + k; }
};


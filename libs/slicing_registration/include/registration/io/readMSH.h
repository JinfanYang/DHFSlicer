// This is copied from libigl... Libigl does not instantiate this function
// in the header file. Therefore, it cannot be compiled as a static library.
// 
// This file is part of libigl, a simple c++ geometry processing library.
// 
// Copyright (C) 2018 Alec Jacobson <alecjacobson@gmail.com>
// 
// This Source Code Form is subject to the terms of the Mozilla Public License 
// v. 2.0. If a copy of the MPL was not distributed with this file, You can 
// obtain one at http://mozilla.org/MPL/2.0/.
#ifndef IGL_READMSH_H
#define IGL_READMSH_H

#include <Eigen/Geometry>
#include <string>

namespace io
{
  // Read a mesh (e.g., tet mesh) from a gmsh .msh file
  // 
  // Inputs:
  //   filename  path to .msh file
  // Outputs:
  //    V  #V by 3 list of 3D mesh vertex positions
  //    T  #T by ss list of 3D ss-element indices into V (e.g., ss=4 for tets)
  // Returns true on success
  bool readMSH(const std::string & filename,
               Eigen::MatrixXd &V,
               Eigen::MatrixXi &T);
};

#endif

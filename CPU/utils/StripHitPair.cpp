/***********************************************************************
 * Module Map Graph library
 * Track reconstruction for HEP
 * copyright © 2023 TORRES Heberth
 * copyright © 2026 COLLARD Christophe
 * Laboratoire des 2 Infinis - Toulouse - France (L2IT)
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at https://mozilla.org/MPL/2.0/.
 **********************************************************************/

#include <iostream>
#include <TVector3.h>
#include <strip_hit_pair>
#include <strip_module_DB>
#include <space_point>
#include <hit>
#include <TTree_hits>

int main(int argc, char* argv[])
{
  // initialize the strip module database
  // do this only once before your loop
  strip_module_DB<data_type1> stripModuleDB ("stripModules_v00_2023-06-07.root");
  uint64_t pid = -1; // unknown pid

  // hit pair input info
  std::string in_hardware = "STRIP";
  int in_barrel_endcap = 0;
  int in_layer_disk = 1;
  int in_eta_module = -1;
  int in_phi_module = 16;
  std::vector<data_type1> in_spoint = {-488.140, 279.543, -1.334}; // (x,y,z)
  std::vector<data_type1> in_cluster1 = {-488.314, 279.360, -12.380};
  std::vector<data_type1> in_cluster2 = {-493.017, 283.730, -13.247};

  std::string out_hardware = "STRIP";
  int out_barrel_endcap = 0;
  int out_layer_disk = 2;
  int out_eta_module = -1;
  int out_phi_module = 22;
  std::vector<data_type1> out_spoint = {-642.903, 416.833, -1.667};
  std::vector<data_type1> out_cluster1 = {-643.307, 416.462, -24.059};
  std::vector<data_type1> out_cluster2 = {-647.437, 421.386, -25.750};

  // retrieve the position of the strip modules
//  std::vector<data_type1> in_module  = stripModuleDB.get_module_position (in_hardware, in_barrel_endcap, in_layer_disk, in_eta_module, in_phi_module);
//  std::vector<data_type1> out_module = stripModuleDB.get_module_position (out_hardware, out_barrel_endcap, out_layer_disk, out_eta_module, out_phi_module);
//std::cout << "in module = " << in_module[0] << " " << in_module[1] << " " << in_module[2] << std::endl;
//std::cout << "out module = " << out_module[0] << " " << out_module[1] << " " << out_module[2] << std::endl;

  // make a StripHitPair: that will do the improved re-calculation of the strip hit positions, etc.
  space_point<data_type1> SP1 (in_hardware, in_barrel_endcap, in_layer_disk, in_eta_module, in_phi_module,
                              in_spoint, in_cluster1, in_cluster2);
  space_point<data_type1> SP2 (out_hardware, out_barrel_endcap, out_layer_disk, out_eta_module, out_phi_module,
                              out_spoint, out_cluster1, out_cluster2);

  TTree_hits<data_type1> hits (false, true);
  hits.add_hit (SP1);
  hits.add_hit (SP2);

  strip_hit_pair<data_type1,data_type2> pair (hits, 0, 1, stripModuleDB);

  // retrieve output info
  std::vector<data_type1> newSpointIn = pair.new_hit_in();
  std::vector<data_type1> newSpointOut = pair.new_hit_out();

  bool passStripRange = pair.pass_strip_range();

  space_point<data_type1> SP3 (in_hardware, in_barrel_endcap, in_layer_disk, in_eta_module, in_phi_module,
                              newSpointIn, in_cluster1, in_cluster2);
  space_point<data_type1> SP4 (out_hardware, out_barrel_endcap, out_layer_disk, out_eta_module, out_phi_module,
                              newSpointOut, out_cluster1, out_cluster2);
  hits.add_hit (SP3);
  hits.add_hit (SP4);

  std::cout << "StripHitPair example:\n\tInner hit:\n\t\tOld space point:";
  std::cout << hits.x(0) << "," << hits.y(0) << "," << hits.z(0)<< " | ";
  std::cout << "\t\tR = " << hits.R(0) << " eta = " << 90. - hits.Eta(0) * 180. / std::numbers::pi << " phi = " << hits.Phi(0) * 180. / std::numbers::pi << std::endl;
  std::cout << "\t\tNew space point:";
  std::cout << newSpointIn[0] << "," << newSpointIn[1] << "," << newSpointIn[2] << " | ";
  std::cout << "\t\tR = " << hits.R(2) << " eta = " << 90. - hits.Eta(2) * 180. / std::numbers::pi << " phi = " << hits.Phi(2) * 180. / std::numbers::pi << std::endl;

  std::cout << "\tOuter hit:\n\t\tOld space point:";
  std::cout << hits.x(1) << "," << hits.y(1) << "," << hits.z(1) << " | ";
  std::cout << "\t\tR = " << hits.R(1) << " eta = " << 90. - hits.Eta(1) * 180 / std::numbers::pi << " phi = " << hits.Phi(1) * 180. / std::numbers::pi << std::endl;
  std::cout << "\t\tNew space point:";
  std::cout << newSpointOut[0] << "," << newSpointOut[1] << "," << newSpointOut[2] << " | ";
  std::cout << "\t\tR = " << hits.R(3) << " eta = " << 90. - hits.Eta(3) * 180. / std::numbers::pi << " phi = " << hits.Phi(3) * 180. / std::numbers::pi << std::endl;
  std::cout << "\tPass or fail compatibility with the strip cluster pairs: ";
  if (passStripRange) std::cout << green << "passed" << reset;
  else std::cout << red << "failed" << reset;

  return 0;
}

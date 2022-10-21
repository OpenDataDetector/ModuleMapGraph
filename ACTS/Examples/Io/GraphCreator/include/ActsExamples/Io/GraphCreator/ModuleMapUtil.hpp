// This file is part of the Acts project.
//
// Copyright (C) 2017-2018 CERN for the benefit of the Acts project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#pragma once

#include "ActsExamples/Io/GraphCreator/ModuleMap.hpp"
#include <string>

namespace ActsExamples {

bool areDiffInt(const unsigned int& i1, const unsigned int& i2, const std::string& msg);
bool areDiffDouble(const double& f1, const double& f2, const double& eps, const std::string& msg);
bool moduleMapDiff(const ModuleMap& mm1, const ModuleMap& mm2, const double& eps=1e-10);

}
/**
 * @file test_surface_binding.hpp
 * @brief The limit surface at an arbitrary barycentric point
 * (include/mesh/Limit_surface_point.hpp) and the scaffolding bond to it
 * (Param::scaffoldingBindingSite = surface).
 */
#pragma once

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "Dynamics.hpp"
#include "Parameters.hpp"
#include "Run_simulation.hpp"
#include "dynamics/Protein_assembly.hpp"
#include "io/io.hpp"
#include "mesh/Limit_surface_point.hpp"
#include "mesh/Mesh.hpp"
#include "model/Record.hpp"

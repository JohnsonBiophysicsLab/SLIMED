/**
 * @file test_protein_assembly.hpp
 * @brief The protein assembly of the dynamics (Param::proteinAssembly*,
 * docs/protein_assembly.md).
 */
#pragma once

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "Dynamics.hpp"
#include "Parameters.hpp"
#include "Run_simulation.hpp"
#include "dynamics/Protein_assembly.hpp"
#include "io/io.hpp"
#include "model/Record.hpp"

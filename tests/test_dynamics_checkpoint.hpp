/**
 * @file test_dynamics_checkpoint.hpp
 * @brief Checkpoint and restart of the dynamics driver
 * (include/io/Dynamics_checkpoint.hpp, docs/protein_assembly.md section
 * "Checkpoint and restart").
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
#include "io/Binary_stream.hpp"
#include "io/Dynamics_checkpoint.hpp"
#include "io/Dynamics_seed.hpp"
#include "io/Trajectory_file.hpp"
#include "io/io.hpp"
#include "model/Record.hpp"

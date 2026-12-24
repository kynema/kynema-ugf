// Copyright 2017 National Technology & Engineering Solutions of Sandia, LLC
// (NTESS), National Renewable Energy Laboratory, University of Texas Austin,
// Northwest Research Associates. Under the terms of Contract DE-NA0003525
// with NTESS, the U.S. Government retains certain rights in this software.
//
// This software is released under the BSD 3-clause license. See LICENSE file
// for more details.
//

#include <gtest/gtest.h>

#include "AuxFunctionAlgorithm.h"
#include "FieldTypeDef.h"
#include "Realm.h"
#include "SolutionOptions.h"
#include "TimeIntegrator.h"
#include "mesh_motion/MeshMotionAlg.h"
#include "user_functions/SloshingTankVOFAuxFunction.h"

#include "UnitTestRealm.h"
#include "UnitTestUtils.h"

#include <cmath>
#include <string>
#include <vector>

// A user function initial condition must be evaluated at the moved
// coordinates. Mesh motion updates current_coordinates on the device, so on GPU
// builds this fails if AuxFunctionAlgorithm reads stale host coordinates. Do
// not sync current_coordinates to the host in this test: that would hide it.
TEST(meshMotion, NGP_user_function_ic_uses_moved_coordinates)
{
  const std::vector<double> displacement{-0.5, 0.25, -2.0};
  const YAML::Node motionNode = YAML::Load(
    "mesh_motion:                            \n"
    "  - name: translate                     \n"
    "    mesh_parts: [ block_1 ]             \n"
    "    motion:                             \n"
    "     - type: translation                \n"
    "       displacement: [-0.5, 0.25, -2.0] \n")["mesh_motion"];

  // water level, amplitude, kappa, interface thickness
  const std::vector<double> vofParams{0.0, 0.1, 0.25, 1.0};

  unit_test_utils::KynemaUGFTest kynema_ugfObj;
  sierra::kynema_ugf::Realm& realm = kynema_ugfObj.create_realm();
  realm.solutionOptions_->meshMotion_ = true;

  sierra::kynema_ugf::TimeIntegrator timeIntegrator;
  timeIntegrator.secondOrderTimeAccurate_ = false;
  realm.timeIntegrator_ = &timeIntegrator;

  auto& meta = realm.meta_data();
  realm.register_nodal_fields(
    stk::mesh::PartVector(1, &(meta.universal_part())));
  sierra::kynema_ugf::ScalarFieldType& vof =
    meta.declare_field<double>(stk::topology::NODE_RANK, "volume_of_fluid");
  stk::mesh::put_field_on_mesh(vof, meta.universal_part(), nullptr);

  // z spans [0, 4] in the file and [-2, 2] after the motion
  unit_test_utils::fill_hex8_mesh("generated:2x2x4", realm.bulk_data());
  ASSERT_EQ("current_coordinates", realm.get_coordinates_name());

  // same order as Realm::initialize_prolog and populate_initial_condition
  realm.init_current_coordinates();
  sierra::kynema_ugf::MeshMotionAlg meshMotionAlg(
    realm.bulk_data(), motionNode);
  meshMotionAlg.initialize(0.0);

  stk::mesh::Part* block = meta.get_part("block_1");
  ASSERT_NE(nullptr, block);
  sierra::kynema_ugf::AuxFunctionAlgorithm icAlg(
    realm, block, &vof,
    new sierra::kynema_ugf::SloshingTankVOFAuxFunction(vofParams),
    stk::topology::NODE_RANK);
  icAlg.execute();

  // gold values come from the file coordinates plus the displacement
  const auto* modelCoords =
    meta.get_field<double>(stk::topology::NODE_RANK, "coordinates");
  modelCoords->sync_to_host();
  vof.sync_to_host();

  const double tol = 1.0e-12;
  const stk::mesh::Selector sel =
    *block & (meta.locally_owned_part() | meta.globally_shared_part());
  for (const auto* b :
       realm.bulk_data().get_buckets(stk::topology::NODE_RANK, sel)) {
    for (const auto node : *b) {
      const double* xyz = stk::mesh::field_data(*modelCoords, node);
      const double x = xyz[0] + displacement[0];
      const double y = xyz[1] + displacement[1];
      const double z = xyz[2] + displacement[2];
      const double z0 =
        vofParams[0] + vofParams[1] * std::exp(-vofParams[2] * (x * x + y * y));
      const double gold = 0.5 - 0.5 * std::erf((z - z0) / vofParams[3]);
      EXPECT_NEAR(gold, *stk::mesh::field_data(vof, node), tol);
    }
  }
}

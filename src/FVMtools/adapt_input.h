// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#ifndef LOCI_FVMTOOLS_ADAPT_INPUT_H
#define LOCI_FVMTOOLS_ADAPT_INPUT_H

#include <FVMAdapt/parametric_plan.h>

#include <map>

namespace FVMTools {
  /// Files, controls and optional saved history for marker and refine.
  struct AdaptInput {
    std::string mesh, tagFile, outputMesh, outputPlan, cellParents ;
    Loci::RefinementOptions options ;
    Loci::RefinementState state ;
  } ;

  /// Parse requests and restore controls from -r before applying command-line overrides.
  AdaptInput readAdaptInput(int argc, char **argv, bool meshOutput) ;

  /// Apply the shared optional quality controls after reading a saved plan.
  void applyQualityOptions(const std::map<std::string, std::string> &, Loci::RefinementOptions &) ;

  /// Print quality controls on rank zero.
  void showQualityHelp() ;

  /// Print marker or refine usage on rank zero.
  void showAdaptHelp(bool meshOutput) ;
}

#endif

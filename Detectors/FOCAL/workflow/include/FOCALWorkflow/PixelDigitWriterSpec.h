// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#ifndef ALICEO2_FOCAL_PIXELDIGITWRITERSPEC_H
#define ALICEO2_FOCAL_PIXELDIGITWRITERSPEC_H

#include "Framework/DataProcessorSpec.h"

namespace o2
{
namespace focal
{

// writes focal-e pixel digits to focalpixeldigits.root
o2::framework::DataProcessorSpec getFOCALPixelDigitWriterSpec(bool mctruth = true);

} // namespace focal
} // namespace o2

#endif // ALICEO2_FOCAL_PIXELDIGITWRITERSPEC_H

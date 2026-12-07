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

/// \file PixelLayer.cxx
/// \brief Definition of the FOCAL PixelLayer class
/// \author nick.sundstrom@cern.ch

#include "FOCALSimulation/PixelLayer.h"
#include "FOCALBase/PixelGeometryTGeo.h"

#include "ITSMFTBase/SegmentationAlpide.h"
#include "ITSMFTSimulation/AlpideChip.h"

#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoVolume.h>
#include <fairlogger/Logger.h>

#include <cmath>

using namespace o2::focal;

namespace
{
using Segmentation = o2::itsmft::SegmentationAlpide;

// TODO: ChipPitchX, CarrierThickness, the carrier's x-y size and the string positions
// are placeholders until the engineering drawings are in. Flex and spacers are not
// modelled.
constexpr double ChipThickness = 100.e-4; // November 2024 drawing, p. 6
constexpr double SensorThickness = Segmentation::SensorLayerThickness;
constexpr double ChipPitchX = Segmentation::SensorSizeCols;
constexpr int ChipsPerString[2] = {15, 12}; // type A, type B
constexpr int StringsPerLayer = 6;
constexpr double CarrierThickness = 0.2;
constexpr double ActiveGapY = 0.002;
constexpr double ActivePitchY = Segmentation::ActiveMatrixSizeRows + ActiveGapY;
constexpr double ActiveRowOffsetY =
  0.5 * (Segmentation::PassiveEdgeReadOut - Segmentation::PassiveEdgeTop);
constexpr double StringZ = 0.5 * (CarrierThickness + ChipThickness);

/// \brief Centre of a string in the layer frame and the carrier face it sits on
struct StringPlacement {
  double y;
  double z;
  bool backFace;
};

// Strings alternate between the carrier faces
// their active rows butt in projection
constexpr std::array<StringPlacement, StringsPerLayer> StringPlacements = {{
  {-2.5 * ActivePitchY + ActiveRowOffsetY, -StringZ, true},
  {-1.5 * ActivePitchY - ActiveRowOffsetY, +StringZ, false},
  {-0.5 * ActivePitchY + ActiveRowOffsetY, -StringZ, true},
  {+0.5 * ActivePitchY - ActiveRowOffsetY, +StringZ, false},
  {+1.5 * ActivePitchY + ActiveRowOffsetY, -StringZ, true},
  {+2.5 * ActivePitchY - ActiveRowOffsetY, +StringZ, false},
}};
} // namespace

//__________________________________________________________________________
PixelLayer::PixelLayer(double sizeX, double sizeY, double sizeZ, double beamSideMargin, TGeoMedium* air, TGeoMedium* carrier)
  : mSize{sizeX, sizeY, sizeZ}, mBeamSideMargin(beamSideMargin), mAir(air)
{
  // ROOT's overlap check compares box corners,
  // so it misses identical chips aligned in x and z
  for (int i = 0; i < StringsPerLayer; i++) {
    for (int j = i + 1; j < StringsPerLayer; j++) {
      if (StringPlacements[i].z == StringPlacements[j].z &&
          std::abs(StringPlacements[i].y - StringPlacements[j].y) < Segmentation::SensorSizeRows) {
        LOG(fatal) << "FOCAL pixel strings " << i << " and " << j << " overlap on the same carrier face";
      }
    }
  }

  mChip = createChip();
  mStrings = {createString(StringType::A), createString(StringType::B)};

  mCarrier = gGeoManager->MakeBox("FOCALPixelCarrier", carrier, 0.5 * sizeX, 0.5 * sizeY, 0.5 * CarrierThickness);
  mCarrier->SetLineColor(kGray);
  mVolumeNames.emplace_back(mCarrier->GetName());
}

//__________________________________________________________________________
TGeoVolume* PixelLayer::createChip()
{
  // The MetalStack volume inside the chip is shared with ITS and MFT, so it is not
  // listed in mVolumeNames
  mVolumeNames.emplace_back(PixelGeometryTGeo::ChipVolumeName);
  mVolumeNames.emplace_back(PixelGeometryTGeo::SensorVolumeName);
  return o2::itsmft::AlpideChip::createChip(0.5 * ChipThickness, 0.5 * SensorThickness,
                                            PixelGeometryTGeo::ChipVolumeName, PixelGeometryTGeo::SensorVolumeName);
}

//__________________________________________________________________________
TGeoVolume* PixelLayer::createString(StringType type)
{
  const bool typeA = type == StringType::A;
  const int nChips = ChipsPerString[typeA ? 0 : 1];
  TGeoVolume* stringVolume = new TGeoVolumeAssembly(typeA ? "FOCALPixelStringA" : "FOCALPixelStringB");
  for (int iChip = 0; iChip < nChips; iChip++) {
    // chip columns -> string +x, chip rows -> string +y
    // chip thickness (collection side) -> string +z
    // two rotations needed because alpide segmentation is from istmft
    auto* rotation = new TGeoRotation();
    rotation->RotateX(90.);
    rotation->RotateZ(90.);
    stringVolume->AddNode(mChip, iChip, new TGeoCombiTrans((iChip - 0.5 * (nChips - 1)) * ChipPitchX, 0., 0., rotation));
  }
  return stringVolume;
}

//__________________________________________________________________________
TGeoVolume* PixelLayer::createLayer(Half half, StringType type)
{
  const bool isInner = half == Half::I;
  const int typeIndex = type == StringType::A ? 0 : 1;
  const std::string name = std::string("FOCALPixelLayer") + (isInner ? "I" : "O") + (typeIndex == 0 ? "A" : "B");
  TGeoVolume* layerVolume = gGeoManager->MakeBox(name.c_str(), mAir, 0.5 * mSize[0], 0.5 * mSize[1], 0.5 * mSize[2]);
  mVolumeNames.push_back(name);

  layerVolume->AddNode(mCarrier, 0);

  // the beam-side edge is -x for a FOCAL-I layer, +x for a FOCAL-O layer
  const double stringLength = ChipsPerString[typeIndex] * ChipPitchX;
  const double x = (isInner ? -1. : 1.) * (0.5 * mSize[0] - mBeamSideMargin - 0.5 * stringLength);
  for (int iString = 0; iString < StringsPerLayer; iString++) {
    const auto& placement = StringPlacements[iString];
    auto* rotation = new TGeoRotation();
    if (placement.backFace) {
      rotation->RotateX(180.);
    }
    layerVolume->AddNode(mStrings[typeIndex], iString, new TGeoCombiTrans(x, placement.y, placement.z, rotation));
  }
  LOG(debug) << name << ": " << StringsPerLayer << " strings of " << ChipsPerString[typeIndex] << " chips";
  return layerVolume;
}

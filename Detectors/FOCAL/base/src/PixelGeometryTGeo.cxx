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

#include <algorithm>
#include <iterator>
#include <string_view>

#include <TGeoManager.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>
#include <fairlogger/Logger.h>

#include "FOCALBase/PixelGeometryTGeo.h"
#include "ITSMFTBase/SegmentationAlpide.h"
#include "MathUtils/Utils.h"

using namespace o2::focal;

namespace
{
using Segmentation = o2::itsmft::SegmentationAlpide;

// Depth below the ECAL. Detector::ProcessPixelSegment reads the same copy numbers with CurrentVolOffID.
constexpr int ModuleLevel = 1;
constexpr int LayerLevel = 2;
constexpr int StringLevel = 3;
constexpr int ChipLevel = 4;
constexpr int SensorLevel = 5;

constexpr int UnknownLayer = -1;
constexpr int InvalidChipID = -1;

// As in ITS and MFT, the chip frame is centred on the effective sensitive layer, which shares the collection surface with the physical one
constexpr double EffectiveLayerOffsetY = 0.5 * (Segmentation::SensorLayerThickness - Segmentation::SensorLayerThicknessEff);

constexpr int L2GMask = o2::math_utils::bit2Mask(o2::math_utils::TransformType::L2G);

struct ECALNode {
  TGeoVolume* volume = nullptr;
  TGeoHMatrix toGlobal;
};

ECALNode findECAL()
{
  gGeoManager->PushPath();
  if (!gGeoManager->cd(PixelGeometryTGeo::ECALPath)) {
    LOG(fatal) << "FOCAL ECAL volume " << PixelGeometryTGeo::ECALPath << " not found in the geometry";
  }
  const ECALNode ecal{gGeoManager->GetCurrentVolume(), *gGeoManager->GetCurrentMatrix()};
  gGeoManager->PopPath();
  return ecal;
}
} // namespace

std::unique_ptr<PixelGeometryTGeo> PixelGeometryTGeo::sInstance;

//__________________________________________________________________________
PixelGeometryTGeo* PixelGeometryTGeo::Instance()
{
  if (!sInstance) {
    sInstance = std::make_unique<PixelGeometryTGeo>();
    sInstance->Build(L2GMask);
  }
  return sInstance.get();
}

//__________________________________________________________________________
void PixelGeometryTGeo::Build(int loadTrans)
{
  if (isBuilt()) {
    LOG(error) << "Geometry already built";
    return;
  }
  if (!gGeoManager) {
    LOG(fatal) << "Geometry is not loaded";
  }
  enumerateChips();
  setSize(getNumberOfPixelLayers() * mChipsPerLayerAllModules);
  fillMatrixCache(loadTrans);
}

//__________________________________________________________________________
void PixelGeometryTGeo::enumerateChips()
{
  const std::vector<ChipPlacement> chips = readChipPlacements();
  if (chips.empty()) {
    LOG(fatal) << "No FOCAL pixel chips (" << SensorVolumeName
               << ") found in the geometry";
  }
  for (const auto& chip : chips) {
    addToLayout(chip);
  }
  assignFirstChipInLayer();
}

//__________________________________________________________________________
std::vector<PixelGeometryTGeo::ChipPlacement> PixelGeometryTGeo::readChipPlacements()
{
  // Read one chip placement for each sensitive volume below the ECAL.
  const ECALNode ecal = findECAL();
  std::vector<ChipPlacement> chips;
  TGeoIterator nodes(ecal.volume);
  while (const TGeoNode* node = nodes()) {
    if (std::string_view(node->GetVolume()->GetName()) == SensorVolumeName) {
      chips.push_back(extractSensorTransform(nodes, ecal.toGlobal));
    }
  }
  return chips;
}

//__________________________________________________________________________
PixelGeometryTGeo::ChipPlacement PixelGeometryTGeo::extractSensorTransform(
  const TGeoIterator& nodes, const TGeoHMatrix& ecalToGlobal)
{
  if (nodes.GetLevel() != SensorLevel) {
    LOG(fatal) << "FOCAL pixel sensor found at depth " << nodes.GetLevel()
               << " below the ECAL, expected module/layer/string/chip/sensor";
  }
  const TGeoTranslation toEffectiveLayer(0., EffectiveLayerOffsetY, 0.);
  ChipPlacement chip;
  chip.moduleCopy = nodes.GetNode(ModuleLevel)->GetNumber();
  chip.layerCopy = nodes.GetNode(LayerLevel)->GetNumber();
  chip.stringCopy = nodes.GetNode(StringLevel)->GetNumber();
  chip.chipCopy = nodes.GetNode(ChipLevel)->GetNumber();
  chip.localToGlobal = ecalToGlobal;
  chip.localToGlobal.Multiply(nodes.GetCurrentMatrix());
  chip.localToGlobal.Multiply(&toEffectiveLayer);
  return chip;
}

//__________________________________________________________________________
void PixelGeometryTGeo::addToLayout(const ChipPlacement& chip)
{
  Module& focalModule = mModulesByCopy[chip.moduleCopy];
  focalModule.stringsPerLayer =
    std::max(focalModule.stringsPerLayer, chip.stringCopy + 1);
  focalModule.chipsPerString = std::max(focalModule.chipsPerString, chip.chipCopy + 1);
  mLayerCopies.insert(chip.layerCopy);
}

//__________________________________________________________________________
void PixelGeometryTGeo::assignFirstChipInLayer()
{
  mChipsPerLayerAllModules = 0;
  for (auto& [moduleCopy, focalModule] : mModulesByCopy) {
    focalModule.firstChipInLayer = mChipsPerLayerAllModules;
    mChipsPerLayerAllModules += focalModule.chipsPerLayer();
  }
}

//__________________________________________________________________________
void PixelGeometryTGeo::fillMatrixCache(int /*mask*/)
{
  auto& cacheL2G = getCacheL2G();
  cacheL2G.setSize(mSize);
  for (const auto& chip : readChipPlacements()) {
    const int chipID =
      getChipID(chip.moduleCopy, chip.layerCopy, chip.stringCopy, chip.chipCopy);
    cacheL2G.setMatrix(Mat3D(chip.localToGlobal), chipID);
  }
}

//__________________________________________________________________________
int PixelGeometryTGeo::getChipID(int moduleCopy, int layerCopy, int stringCopy,
                                 int chipCopy) const
{
  const Module* focalModule = findModule(moduleCopy);
  const int layer = getLayerIndex(layerCopy);
  if (!focalModule || layer == UnknownLayer ||
      !focalModule->hasChip(stringCopy, chipCopy)) {
    return InvalidChipID;
  }
  const int firstChipInModule =
    layer * mChipsPerLayerAllModules + focalModule->firstChipInLayer;
  return firstChipInModule + stringCopy * focalModule->chipsPerString + chipCopy;
}

//__________________________________________________________________________
const PixelGeometryTGeo::Module* PixelGeometryTGeo::findModule(int moduleCopy) const
{
  const auto found = mModulesByCopy.find(moduleCopy);
  return found == mModulesByCopy.end() ? nullptr : &found->second;
}

//__________________________________________________________________________
int PixelGeometryTGeo::getLayerIndex(int layerCopy) const
{
  const auto found = mLayerCopies.find(layerCopy);
  return found == mLayerCopies.end()
           ? UnknownLayer
           : static_cast<int>(std::distance(mLayerCopies.begin(), found));
}

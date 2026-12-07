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
#ifndef ALICEO2_FOCAL_PIXELGEOMETRYTGEO_H
#define ALICEO2_FOCAL_PIXELGEOMETRYTGEO_H

#include <map>
#include <memory>
#include <set>
#include <vector>
#include <TGeoMatrix.h>
#include "ITSMFTBase/GeometryTGeo.h"

class TGeoIterator;

namespace o2::focal
{

/// \class PixelGeometryTGeo
/// \brief ALPIDE chip view of the FoCal-E pixel layers for the ITSMFT digitizer
///
/// One chip per placement of the sensor volume built by o2::itsmft::AlpideChip, found below the ECAL as
/// module / layer / string / chip / sensor. The chip frame is the sensor volume frame, as in ITS and MFT
/// (x: rows, y: thickness with +y on the collection side, z: columns), so o2::itsmft::Digitizer can be used as is.
/// Chip IDs are dense indices sorted by (layer, module, string, chip); they are not readout addresses.
/// A chip is addressed by the copy numbers of its module, layer (= FoCal layer), string and chip volumes.
class PixelGeometryTGeo : public o2::itsmft::GeometryTGeo
{
 public:
  static constexpr const char* ChipVolumeName = "FOCALPixelChip";
  static constexpr const char* SensorVolumeName = "FOCALPixelSensor";
  static constexpr const char* ECALPath = "/cave_1/barrel_1/FOCAL_1/ECAL_1";

  PixelGeometryTGeo() : o2::itsmft::GeometryTGeo(o2::detectors::DetID::FOC) {}

  static PixelGeometryTGeo* Instance();
  void Build(int loadTrans) override;
  void fillMatrixCache(int mask) override;
  int getLayer(int chipID) const override { return chipID / mChipsPerLayerAllModules; }
  int getNumberOfPixelLayers() const { return static_cast<int>(mLayerCopies.size()); }
  int getChipID(int moduleCopy, int layerCopy, int stringCopy, int chipCopy) const;

 private:
  /// \brief Copy numbers of a placed chip and the local-to-global transform of its
  /// sensitive layer
  struct ChipPlacement {
    int moduleCopy = 0;
    int layerCopy = 0;
    int stringCopy = 0;
    int chipCopy = 0;
    TGeoHMatrix localToGlobal;
  };

  /// \brief Chips of one pixel layer in one module; a module holds the same layer at every pixel depth
  struct Module {
    int stringsPerLayer = 0;
    int chipsPerString = 0;
    int firstChipInLayer = 0;

    int chipsPerLayer() const { return stringsPerLayer * chipsPerString; }
    bool hasChip(int stringCopy, int chipCopy) const { return stringCopy >= 0 && stringCopy < stringsPerLayer && chipCopy >= 0 && chipCopy < chipsPerString; }
  };

  static std::vector<ChipPlacement> readChipPlacements();
  static ChipPlacement extractSensorTransform(const TGeoIterator& nodes,
                                              const TGeoHMatrix& ecalToGlobal);

  void enumerateChips();
  void addToLayout(const ChipPlacement& chip);
  void assignFirstChipInLayer();

  const Module* findModule(int moduleCopy) const;
  int getLayerIndex(int layerCopy) const;

  std::map<int, Module> mModulesByCopy;
  std::set<int> mLayerCopies;
  int mChipsPerLayerAllModules = 0;

  static std::unique_ptr<PixelGeometryTGeo> sInstance;
};

} // namespace o2::focal

#endif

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

#ifndef ALICEO2_FOCAL_PIXELLAYER_H_
#define ALICEO2_FOCAL_PIXELLAYER_H_

#include <array>
#include <string>
#include <vector>

class TGeoMedium;
class TGeoVolume;

namespace o2::focal
{
/// \class PixelLayer
/// \brief Builds the pixel layers of the FoCal-E modules from physical ALPIDE chips
///
/// ALPIDE chip (o2::itsmft::AlpideChip, built once)
///   -> string (chips run along x; type A: 15 chips, type B: 12 chips for the
///   beam-pipe (middle) row)
///     -> layer (6 strings on the two faces of one carrier (3 per side), in an air envelope; its
///     copy number is the layer in the module)
///       -> module (full-depth stack of pad and pixel layers, built by Detector; the
///       "FoCal-E module" of the FoCal TDR, CERN-LHCC-2024-004, Sec. 3)
///         -> FOCAL-I / FOCAL-O (the two halves of the detector)
///
/// Layer frame: x along the strings, y transverse, z along the beam, origin at the
/// envelope centre. 
class PixelLayer
{
 public:
  enum class StringType { A,
                          B };
  /// Detector half. FOCAL-I is on the side of the LHC centre (+x), FOCAL-O on the
  /// outside (-x).
  enum class Half { I,
                    O };

  /// \param sizeX, sizeY, sizeZ full size of the layer envelope (cm)
  /// \param beamSideMargin distance from the beam-side edge of the envelope to the
  /// first chip (cm)
  /// \param air, carrier media of the envelope and of the carrier
  PixelLayer(double sizeX, double sizeY, double sizeZ, double beamSideMargin, TGeoMedium* air, TGeoMedium* carrier);

  /// \brief Envelope with the carrier and six strings of the given type, to be placed
  /// in a module by the caller
  TGeoVolume* createLayer(Half half, StringType type);

  /// \brief Names of the volumes built so far, for the caller to register (see Detector::InitializeO2Detector)
  const std::vector<std::string>& getVolumeNames() const { return mVolumeNames; }

 private:
  TGeoVolume* createChip();
  TGeoVolume* createString(StringType type);

  std::array<double, 3> mSize; ///< full size of the layer envelope (cm)
  double mBeamSideMargin;      ///< distance from the beam-side edge of the envelope to the first chip (cm)
  TGeoMedium* mAir = nullptr;
  TGeoVolume* mChip = nullptr;                              ///< shared by all strings
  TGeoVolume* mCarrier = nullptr;                           ///< shared by all layers
  std::array<TGeoVolume*, 2> mStrings = {nullptr, nullptr}; ///< type A, type B; shared by all layers
  std::vector<std::string> mVolumeNames;                    ///< real (non-assembly) volumes built here
};
} // namespace o2::focal

#endif // ALICEO2_FOCAL_PIXELLAYER_H_

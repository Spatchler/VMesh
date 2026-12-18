#include "palette.hpp"

using namespace VMesh;

uint8_t Palette::addColour(const Colour& pCol, float pDistance2) {
  if (mColours.size() == 255) {
    uint8_t i = getClosestColour(pCol);
    addColourToList(i, pCol);
    return i;
  }

  if (pDistance2 != -1.f) for (uint i = 0; i < mColours.size(); ++i) {
    if (Colour::distance2(mColours[i], pCol) <= pDistance2) {
      addColourToList(i, pCol);
      return i;
    }
  }

  mColours.emplace_back(pCol);
  mColourCombinationCounts.emplace_back(1);
  return mColours.size() - 1;
}

uint8_t Palette::getClosestColour(const Colour& pCol) {
  float minDist2 = 1.f;
  uint8_t minDist2Index = 0;
  for (uint i = 0; i < mColours.size(); ++i) {
    float dist2 = Colour::distance2(mColours[i], pCol);
    if (dist2 < minDist2) {
      minDist2 = dist2;
      minDist2Index = i;
    }
  }
  return minDist2Index;
}

Colour Palette::getColour(uint8_t pIndex) {
  return mColours.at(pIndex);
}

uint Palette::size() {
  return mColours.size();
}

void Palette::writeToFile(const std::string& pPath) {
  // Open
  std::ofstream fout;
  fout.open(pPath, std::ios::out | std::ios::binary);
  if (!fout.is_open()) throw std::runtime_error("Could not open palette output file");
  // Write
  uint numColours = mColours.size();
  fout << "JASC-PAL\n0100\n" << numColours << "\n";
  for (auto& c: mColours) {
    glm::uvec3 i { c.getGamma() * 255.f };
    fout << i.x << " " << i.y << " " << i.z << "\n";
  }
  // Close
  fout.close();
}

void Palette::readFromFile(const std::string& pPath) {
  // Open
  std::ifstream fin;
  fin.open(pPath, std::ios::binary | std::ios::in);
  if (!fin.is_open()) throw std::invalid_argument("Could not open input palette file");
  // Read
  uint numColours;
  std::string line;
  std::getline(fin, line);
  if (line.substr(0,8) != "JASC-PAL") throw std::invalid_argument("Palette file incorrect format");
  std::getline(fin, line);
  if (line.substr(0,4) != "0100") throw std::invalid_argument("Palette file incorrect format version");
  std::getline(fin, line);
  numColours = std::stoi(line);
  mColours.reserve(numColours);
  mColourCombinationCounts.resize(numColours);
  uint count = 0;
  for (; std::getline(fin, line) && (count < numColours); ++count) {
    std::stringstream s;
    s << line;
    glm::vec3 gamma;
    std::string componentStr;
    for (uint i = 0; i < 3; ++i) {
      std::getline(s, componentStr, ' ');
      gamma[i] = std::stoi(componentStr) / 255.f;
    }
    mColours.emplace_back(Colour(ColourSpace::gamma, gamma));
    mColourCombinationCounts.at(count) = 1;
  }
  if (count != numColours) throw std::overflow_error("Palette file invalid number of colours");
  // Close
  fin.close();
}

void Palette::addColourToList(uint8_t pIndex, const Colour& pCol) {
  glm::vec3 c { mColours.at(pIndex).getOklab() };
  c *= mColourCombinationCounts.at(pIndex);
  c += pCol.getOklab();
  c /= ++mColourCombinationCounts.at(pIndex);
  mColours.at(pIndex) = Colour(ColourSpace::oklab, c);
}


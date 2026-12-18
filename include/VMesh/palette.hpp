#pragma once

#include <glm/glm.hpp>
#define GLM_ENABLE_EXPERIMENTAL
#include <glm/gtx/norm.hpp>

#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <print>

#include "colour.hpp"

namespace VMesh {
  class Palette {
  public:
    Palette() {
      mColours.reserve(255);
      mColourCombinationCounts.reserve(255);
    }

    uint8_t addColour(const Colour& pCol, float pDistance2 = 0.f);
    uint8_t getClosestColour(const Colour& pCol);
    Colour getColour(uint8_t pIndex);

    uint size();

    void writeToFile(const std::string& pPath);
    void readFromFile(const std::string& pPath);
  protected:
    void addColourToList(uint8_t pIndex, const Colour& pCol);
    std::vector<Colour> mColours;
    std::vector<uint> mColourCombinationCounts;
  };
}

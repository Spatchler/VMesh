#pragma once

#include <stb/stb_image.h>

#include <assimp/scene.h>

#include <glm/glm.hpp>

#include <string>
#include <algorithm>
#include <print>

#include "colour.hpp"

namespace VMesh {
  class Texture {
  public:
    Texture(std::string&& pPath, const std::array<aiTextureMapMode, 3>& pMapModes);
    Texture(const aiTexture* pTex, const std::array<aiTextureMapMode, 3>& pMapModes);
    Texture(const Colour& pColour);

    Colour sample(glm::vec2 pTexCoord) const;

    const std::string& getPath() const { return mPath; }

    void release();
  private:
    std::array<aiTextureMapMode, 3> mMapModes;
    bool mIsColour;
    Colour mColour;
    std::string mPath;
    uint8_t* mData;
    glm::ivec2 mSize;
    uint mArea;
    int mNrComponents;
  };
}

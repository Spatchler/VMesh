#pragma once

#include <glm/glm.hpp>
#define GLM_ENABLE_EXPERIMENTAL
#include <glm/gtx/norm.hpp>

#include <print>

namespace VMesh {
  enum class ColourSpace: uint8_t {
    gamma,
    linear,
    oklab
  };

  class Colour { // TODO: Add support for alpha
  public:
    Colour(const ColourSpace& pInputColourSpace, const glm::vec3& pColour); // Could write an rvalue reference overload for pColour

    glm::vec3 getGamma() const { return mGamma; }
    glm::vec3 getLinear() const { return mLinear; }
    glm::vec3 getOklab() const { return mOklab; }

    static float distance2(const Colour& pCola, const Colour& pColb) { return glm::distance2(pCola.getOklab(), pColb.getOklab()); }

    static glm::vec3 gammatolinear(const glm::vec3& gamma) { return glm::pow(gamma, glm::vec3(2.2f)); }
    static glm::vec3 lineartogamma(const glm::vec3& linear) { return glm::pow(linear, glm::vec3(1.f/2.2f)); }
    static glm::vec3 lineartooklab(const glm::vec3& c);
    static glm::vec3 oklabtolinear(const glm::vec3& c);
  private:
    glm::vec3 mGamma;
    glm::vec3 mLinear;
    glm::vec3 mOklab;
  };
}


#include "colour.hpp"

using namespace VMesh;

Colour::Colour(const ColourSpace& pInputColourSpace, const glm::vec3& pColour) {
  // if (pColour.x > 1.f || pColour.x < 0.f ||
  //     pColour.y > 1.f || pColour.y < 0.f ||
  //     pColour.z > 1.f || pColour.z < 0.f)
  //   throw std::invalid_argument(std::format("Colour values have to be normalized, values: {}, {}, {}", pColour.x, pColour.y, pColour.z));

  switch (pInputColourSpace) {
    case ColourSpace::gamma:
      mGamma = pColour;
      mLinear = gammatolinear(mGamma);
      mOklab = lineartooklab(mLinear);
      break;
    case ColourSpace::linear:
      mLinear = pColour;
      mGamma = lineartogamma(mLinear);
      mOklab = lineartooklab(mLinear);
      break;
    case ColourSpace::oklab:
      mOklab = pColour;
      mLinear = oklabtolinear(mOklab);
      mGamma = lineartogamma(mLinear);
      break;
    default:
      mGamma = pColour;
      mLinear = gammatolinear(mGamma);
      mOklab = lineartooklab(mLinear);
      break;
  }
}

// These two fucntions are from https://bottosson.github.io/posts/oklab/#converting-from-linear-srgb-to-oklab
glm::vec3 Colour::lineartooklab(const glm::vec3& c) {
  float l = 0.4122214708f * c.x + 0.5363325363f * c.y + 0.0514459929f * c.z;
	float m = 0.2119034982f * c.x + 0.6806995451f * c.y + 0.1073969566f * c.z;
	float s = 0.0883024619f * c.x + 0.2817188376f * c.y + 0.6299787005f * c.z;

  float l_ = std::cbrtf(l);
  float m_ = std::cbrtf(m);
  float s_ = std::cbrtf(s);

  return {
    0.2104542553f*l_ + 0.7936177850f*m_ - 0.0040720468f*s_,
    1.9779984951f*l_ - 2.4285922050f*m_ + 0.4505937099f*s_,
    0.0259040371f*l_ + 0.7827717662f*m_ - 0.8086757660f*s_,
  };
}

glm::vec3 Colour::oklabtolinear(const glm::vec3& c) {
  float l_ = c.x + 0.3963377774f * c.y + 0.2158037573f * c.z;
  float m_ = c.x - 0.1055613458f * c.y - 0.0638541728f * c.z;
  float s_ = c.x - 0.0894841775f * c.y - 1.2914855480f * c.z;

  float l = l_*l_*l_;
  float m = m_*m_*m_;
  float s = s_*s_*s_;

  return {
		+4.0767416621f * l - 3.3077115913f * m + 0.2309699292f * s,
		-1.2684380046f * l + 2.6097574011f * m - 0.3413193965f * s,
		-0.0041960863f * l - 0.7034186147f * m + 1.7076147010f * s,
  };
}


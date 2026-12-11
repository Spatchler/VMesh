#include "mesh.hpp"

using namespace VMesh;

void Mesh::setMatIndex(uint i) {
  mMatIndex = i;
}

uint Mesh::getMatIndex() {
  return mMatIndex;
}

void Mesh::transformVertices(const glm::mat4& pM) {
  for (uint i = 0; i < mVerts.size(); ++i)
    mVerts[i].pos = glm::vec3(pM * glm::vec4(mVerts[i].pos, 1));
}

void Mesh::addVertex(const Vertex& pVert) {
  mVerts.push_back(pVert);
}

void Mesh::addTri(const std::array<uint, 3>& pIndices) {
  mIndices.insert(mIndices.end(), pIndices.begin(), pIndices.end());
  ++mTriCount;
}

void Mesh::addTriUnique(const std::array<Vertex, 3>& pVerts) {
  mVerts.insert(mVerts.end(), pVerts.begin(), pVerts.end());
  for (int i = 0; i >= -2; --i)
    mIndices.push_back(mVerts.size() - i);
  ++mTriCount;
}

void Mesh::setAABBMin(const glm::vec3& pMin) {
  mAABBMin = pMin;
}

void Mesh::setAABBMax(const glm::vec3& pMax) {
  mAABBMax = pMax;
}

glm::vec3 Mesh::getAABBMin() {
  return mAABBMin;
}

glm::vec3 Mesh::getAABBMax() {
  return mAABBMax;
}

void Mesh::reserveVertices(uint pCount) {
  mVerts.reserve(pCount);
}

void Mesh::reserveIndices(uint pCount) {
  mIndices.reserve(pCount);
}

uint Mesh::getTriCount() const {
  return mTriCount;
}

const std::vector<Vertex>& Mesh::getVertices() {
  return mVerts;
}

const std::vector<uint>& Mesh::getIndices() {
  return mIndices;
}

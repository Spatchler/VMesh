#pragma once

#include <print>
#include <queue>
#include <vector>
#include <array>
#include <limits>
#include <memory>

#include "voxelGrid.hpp"
#include "tasks.hpp"

namespace VMesh {
  struct OctreeMetadata {
    void loadFromFile(std::ifstream& fin);
    void print();
    std::array<uint8_t, 3> fileVersion;
    uint32_t resolution;
    uint32_t paletteSize;
    uint32_t numIndices;
  };
  
  struct OctreeNode {
    OctreeNode() = default;
    OctreeNode(uint32_t i) noexcept : index(i) {};
    uint32_t index = 0;
    std::array<std::shared_ptr<OctreeNode>, 8> children;
  };
  
  class OctreeNodePalette {
  public:
    OctreeNodePalette(uint pSize);

    void resize(uint pSize);

    uint size() { return mNodes.size(); };

    std::vector<std::shared_ptr<OctreeNode>> mNodes;
  };
  
  uint toChildIndex(const glm::uvec3& pPos);
  glm::uvec3 toChildPos(uint8_t pIndex);

  class Octree {
  public:
    Octree(uint pResolution, OctreeNodePalette* pPalette);
    Octree(Model& pModel, uint pResolution,  uint pSubdivisionLevel, VoxelizationOptions& pVoxelizationOptions, std::shared_ptr<Palette> pPalette, std::shared_ptr<Tasks::Task>& pTask);
    Octree(ColourVoxelGrid& pGrid, OctreeNodePalette* pPalette, std::atomic<uint64_t>* pCompletedCount = nullptr);

    void attach(Octree& pOctree, const glm::uvec3& pOrigin);

    std::vector<std::array<uint32_t, 8>> generateIndices();

    uint getResolution();

    void write(std::string pPath, std::vector<std::array<uint32_t, 8>>& pIndices); // TODO: This function needs to be changed, possibly made static

    void generateNode();

    void processNode(std::shared_ptr<OctreeNode> pNode, std::vector<std::array<uint32_t*, 8>>& pArangement, std::queue<std::shared_ptr<OctreeNode>>& pQueue);

    uint mResolution {0};
    std::vector<std::shared_ptr<OctreeNode>> mNodes;
    OctreeNodePalette* mPalette {}; // TODO: Use shared ptr instead of raw ptr
  };
  
  class BinaryOctree {
  public:
    BinaryOctree(uint pResolution);
    BinaryOctree(Model& pModel, uint pResolution,  uint pSubdivisionLevel, VoxelizationOptions& pVoxelizationOptions, std::shared_ptr<Tasks::Task>& pTask);
    BinaryOctree(BinaryVoxelGrid& pGrid, OctreeNodePalette* pPalette, std::atomic<uint64_t>* pCompletedCount = nullptr);

    void attach(BinaryOctree& pOctree, const glm::uvec3& pOrigin);

    std::vector<std::array<uint32_t, 8>> generateIndices();

    uint getResolution() { return mResolution; }

    void write(std::string pPath, std::vector<std::array<uint32_t, 8>>& pIndices); // TODO: This function needs to be changed, possibly made static

    void generateNode();

    void processNode(std::shared_ptr<OctreeNode> pNode, std::vector<std::array<uint32_t*, 8>>& pArangement, std::queue<std::shared_ptr<OctreeNode>>& pQueue);

    uint mResolution {0};
    std::vector<std::shared_ptr<OctreeNode>> mNodes;
    OctreeNodePalette* mPalette {}; // TODO: Use shared ptr instead of raw ptr
  };
}

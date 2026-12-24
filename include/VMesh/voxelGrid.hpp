#pragma once

#include "model.hpp"
#include "texture.hpp"
#include "palette.hpp"

#include <glm/gtc/type_ptr.hpp>

#include <cassert>

#include <filesystem>
#include <future>
#include <atomic>
#include <sstream>
#include <fstream>
#include <iostream>
#include <functional>
#include <bitset>

namespace VMesh {
  typedef std::pair<std::vector<uint8_t>, std::vector<uint64_t>> CompressedVoxelData_t;

  struct Triangle {
    std::array<Vertex, 3> verts;
    glm::vec3 normal;
    glm::vec3 absNormal;
    glm::mat3 barycentricMat {1.f};
  };

  struct VoxelGridMetadata {
    virtual void loadFromFile(std::ifstream& fin);
    virtual void print() noexcept;
    std::array<uint8_t, 3> fileVersion;
    uint32_t resolution;
    uint8_t paletteSize;
    uint64_t voxelCount;
  };

  struct CompressedVoxelGridMetadata: public VoxelGridMetadata {
    void loadFromFile(std::ifstream& fin) override;
    void print() noexcept override;
    uint32_t countsLen;
  };

  enum class ScaleMode: uint8_t {
    none,
    stretch,
    proportional
  };

  uint64_t zorder(const glm::uvec3& pPos);

  struct VoxelizationOptions {
    bool isBinary {false}, isCreatePalette {true}, isMatrixBarycentric {false}, isTribox {false};
    float addColourDistance2 {0.1f};
    ScaleMode scaleMode {ScaleMode::proportional};
    uint resolution {};
    uint scaleResolution {};
    glm::vec3 origin;
  };

  class BaseVoxelGrid {
  public:
    constexpr uint64_t getVoxelCount() const { return mVoxelCount; }
    constexpr uint64_t getVolume() const { return mVolume; }
    constexpr uint getResolution() const { return mResolution; }
    constexpr uint getResolution2() const { return mResolution2; }
    float getMaxDepth() const { return mMaxDepth; }
  protected:
    uint mResolution {}, mResolution2 {};
    uint64_t mVoxelCount {}, mVolume {};
    float mMaxDepth {};
  };

  class BinaryVoxelGrid: public BaseVoxelGrid {
  public:
    BinaryVoxelGrid(uint pResolution) { init(pResolution); }

    void clear();
    void insert(uint64_t pIndex);
    void insert(const glm::uvec3& pPos) { insert(zorder(pPos)); }
    bool getVoxel(uint64_t pIndex);
    bool getVoxel(const glm::uvec3& pPos) { return getVoxel(zorder(pPos)); }

    void voxelizeModel(Model& pModel, std::atomic<uint64_t>* pTrisComplete, const VoxelizationOptions& pOptions);

    bool isOctreeOctantAllSame(uint64_t pIndex, uint pSize);

    void loadFromFile(const std::filesystem::path& pPath);

    void writeToFile(std::string pPath);
    void writeToFileCompressed(std::string pPath, CompressedVoxelData_t& pCompressedVoxelData);

    CompressedVoxelData_t generateCompressedVoxelData(std::atomic<uint64_t>* pVoxelsComplete);
    const std::vector<uint8_t>& getVoxelData() { return mVoxelData; }
  private:
    void init(uint pResolution);

    std::vector<uint8_t> mVoxelData;
  };

  class ColourVoxelGrid: public BaseVoxelGrid {
  public:
    ColourVoxelGrid(uint pResolution) { init(pResolution); }

    void clear();
    void insert(uint64_t pIndex, uint8_t pCol);
    void insert(const glm::uvec3& pPos, uint8_t pCol) { insert(zorder(pPos), pCol); }
    uint8_t getVoxel(uint64_t pIndex) { return mVoxelData.at(pIndex); }
    uint8_t getVoxel(const glm::uvec3& pPos) { return getVoxel(zorder(pPos)); }

    void voxelizeModel(Model& pModel, std::atomic<uint64_t>* pTrisComplete, const VoxelizationOptions& pOptions);

    bool isOctreeOctantAllSame(uint64_t pIndex, uint pSize);

    void writeToFile(std::string pPath);
    void writeToFileCompressed(std::string pPath, CompressedVoxelData_t& pCompressedVoxelData);

    void loadFromFile(const std::filesystem::path& pPath);

    CompressedVoxelData_t generateCompressedVoxelData(std::atomic<uint64_t>* pVoxelsComplete);
    const std::vector<uint8_t>& getVoxelData() { return mVoxelData; }

    std::shared_ptr<Palette> mPalette {std::make_shared<Palette>()};
  private:
    void init(uint pResolution);

    void loadVMESHU(std::ifstream& pFin);
    void loadVMESHC(std::ifstream& pFin);
    void loadVOX(std::ifstream& pFin, const std::streamsize& pBufferSize);

    void writeMetadata(std::ofstream& pFout);
    void readMetadata(std::ifstream& pFin);

    std::vector<uint8_t> mVoxelData;
  };

  void intersectVoxelizeMesh(Mesh& pMesh, const glm::mat4& pTransform, std::atomic<uint64_t>* pTrisComplete, const VoxelizationOptions& pOptions, const std::function<void(const Triangle&, const glm::vec3&, uint)>& pInsertFunc);
  void DDAvoxelizeMesh(Mesh& pMesh, const glm::mat4& pTransform, std::atomic<uint64_t>* pTrisComplete, const VoxelizationOptions& pOptions, const std::function<void(const Triangle&, const glm::vec3&, uint)>& pInsertFunc);
  void voxelizeModel(Model& pModel, std::atomic<uint64_t>* pTrisComplete, const VoxelizationOptions& pOptions, const std::function<void(const Triangle&, const glm::vec3&, uint)>& pInsertFunc);

  void DDAvoxelizeTriangle(uint pMatIndex, Triangle& pTri, const VoxelizationOptions& pOptions, const std::function<void(const Triangle&, const glm::vec3&, uint)>& pInsertFunc);

  bool triangleBoxIntersect(const Triangle& pTri, const glm::vec3& pBoxOrigin);
  bool planeBoxOverlap(glm::vec3& pNormal, glm::vec3& pVert);
  void findMinMax(float& a, float& b, float& c, float& pMin, float& pMax);
  bool axistestX01(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax);
  bool axistestX2(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint1, float a, float b, float fa, float fb, float& pMin, float& pMax);
  bool axistestY02(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax);
  bool axistestY1(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint1, float a, float b, float fa, float fb, float& pMin, float& pMax);
  bool axistestZ12(const glm::vec3& pTranslatedTriPoint1, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax);
  bool axistestZ0(const glm::vec3& pTranslatedTriPoint1, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax);

  // Point and triangle vertices all in world space
  glm::vec3 matrixComputeBarycentric(const glm::vec3& pPoint, const Triangle& pTri);
  glm::vec3 cramerComputeBarycentric(const glm::vec3& pPoint, const Triangle& pTri);
  glm::vec2 computeTexCoord(const Triangle& pTri, const glm::vec3& pBarycentric);

  void drawLine2(uint8_t pDominantAxisIndex, float pDominantAxisValue, const glm::vec2& pStart, const glm::vec2& pEnd, const glm::vec2& pDir, const glm::vec2& pDirInv, const VoxelizationOptions& pOptions, const Triangle& pTri, uint pMatIndex, const std::function<void(const Triangle&, const glm::vec3&, uint)>& pInsertFunc);

  glm::vec3 toVec3(float a, float b, float c, uint8_t pDominantAxisIndex);
}


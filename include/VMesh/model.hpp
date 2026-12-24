#pragma once

#include "mesh.hpp"

#include <glm/glm.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/gtc/type_ptr.hpp>

#include <assimp/Importer.hpp>
#include <assimp/scene.h>
#include <assimp/postprocess.h>

namespace VMesh {
  struct ModelNode {
    glm::mat4 mTransform;
    std::vector<uint> mMeshIndices;
  };

  class Model {
  public:
    Model() = default;
    Model(const std::string& pPath);
    void load(const std::string& pPath, bool pShouldLoadMaterials = true);
    const Texture& getDiffuseMap(uint i) { return mDiffuseMaps.at(i); }
    uint getTriCount() { return mTriCount; }
    uint getNumMeshes() { return mMeshes.size(); }
    uint getNumNodes() { return mNodes.size(); }
    Mesh& getMesh(uint i) { return mMeshes.at(i); }
    ModelNode& getNode(uint i) { return mNodes.at(i); }

    glm::vec3 getAABBmin() { return mAABBmin; }
    glm::vec3 getAABBmax() { return mAABBmax; }

    void release() { for (auto& i: mDiffuseMaps) i.release(); }
  private:
    glm::vec3 mAABBmin, mAABBmax;
    uint mTriCount {0};
    std::vector<Mesh> mMeshes;
    std::vector<ModelNode> mNodes;
    std::string mDirectory;
    std::vector<Texture> mDiffuseMaps;
    void processNode(aiNode* pNode, const aiScene* pScene, const glm::mat4& pTransform);
    void processMesh(aiMesh* pMesh, const aiScene* pScene);
    void loadMaterials(const aiScene* pScene);
    static glm::mat4 AItoGLMmat4(const aiMatrix4x4& p);
    static glm::vec3 AItoGLMvec3(const aiVector3D& p);
    static glm::quat AItoGLMquat(const aiQuaternion& p);
  };
}

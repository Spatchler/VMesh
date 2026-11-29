#pragma once

#include "mesh.hpp"

#include <glm/gtc/quaternion.hpp>

#include <assimp/Importer.hpp>
#include <assimp/scene.h>
#include <assimp/postprocess.h>

namespace VMesh {
  struct Node {
    glm::mat4 mTransform;
    uint mMeshIndex;
  };

  class Model {
  public:
    Model() = default;
    Model(const std::string& pPath);
    void load(const std::string& pPath, bool pShouldLoadTexture = false);
    Texture& getDiffuseMap(uint i);
    uint getTriCount();
    uint getNumMeshes();
    Mesh& getMesh(uint i);

    void release();
  private:
    uint mTriCount = 0;
    std::vector<Mesh> mMeshes;
    std::vector<Node> mNodes;
    std::string mDirectory;
    std::vector<Texture> mDiffuseMaps;
    void processNode(aiNode* pNode, const aiScene* pScene);
    void processMesh(aiMesh* pMesh, const aiScene* pScene);
    void loadMaterials(const aiScene* pScene);
    static glm::mat4 AItoGLMmat4(const aiMatrix4x4& p);
    static glm::vec3 AItoGLMvec3(const aiVector3D& p);
    static glm::quat AItoGLMquat(const aiQuaternion& p);
  };
}

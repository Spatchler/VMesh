#include "model.hpp"

using namespace VMesh;

Model::Model(const std::string& pPath) {
  load(pPath);
}

void Model::load(const std::string& pPath, bool pShouldLoadMaterials) {
  Assimp::Importer importer;

  // const aiScene* scene = importer.ReadFile(pPath, aiProcessPreset_TargetRealtime_Quality | aiProcess_Triangulate);
  const aiScene* scene = importer.ReadFile(pPath, aiProcess_Triangulate);

  if (!scene || scene->mFlags & AI_SCENE_FLAGS_INCOMPLETE || !scene->mRootNode)
    throw std::runtime_error(importer.GetErrorString());

  mDirectory = pPath.substr(0, pPath.find_last_of('/'));

  if (pShouldLoadMaterials) loadMaterials(scene);
  else mDiffuseMaps.emplace_back(Colour(ColourSpace::gamma, glm::vec3(1,1,1)));

  mMeshes.reserve(scene->mNumMeshes);
  for (uint i = 0; i < scene->mNumMeshes; ++i)
    processMesh(scene->mMeshes[i], scene);

  // Set mat index back to 0 if we havent loaded the materials, i could have just not set it in the first place
  if (!pShouldLoadMaterials) for (Mesh& m: mMeshes) m.setMatIndex(0);

  processNode(scene->mRootNode, scene, glm::mat4(1.f));

  // Calculate AABB
  mAABBmin = glm::vec3(std::numeric_limits<float>::infinity());
  mAABBmax = glm::vec3(-std::numeric_limits<float>::infinity());
  for (ModelNode& node: mNodes) {
    for (uint i: node.mMeshIndices) {
      Mesh& m {mMeshes.at(i)};
      // mAABBmin = glm::min(mAABBmin, node.mTransform * m.getAABBMin());
      // mAABBmax = glm::max(mAABBmax, node.mTransform * m.getAABBMax());
      const std::vector<Vertex>& verts {m.getVertices()};
      for (const Vertex& vert: verts) {
        glm::vec3 v {node.mTransform * glm::vec4(vert.pos, 1.f)};
        mAABBmin = glm::min(mAABBmin, v);
        mAABBmax = glm::max(mAABBmax, v);
      }
    }
  }
}

void Model::processNode(aiNode* pNode, const aiScene* pScene, const glm::mat4& pParentTransform) {
  glm::mat4 transform {pParentTransform * AItoGLMmat4(pNode->mTransformation)};

  if (pNode->mNumMeshes) {
    mNodes.emplace_back();
    mNodes.back().mTransform = transform;

    mNodes.back().mMeshIndices.reserve(pNode->mNumMeshes);
    for (uint i = 0; i < pNode->mNumMeshes; ++i) {
      mTriCount += mMeshes.at(pNode->mMeshes[i]).getTriCount();
      mNodes.back().mMeshIndices.emplace_back(pNode->mMeshes[i]);
    }
  }

  for (uint i = 0; i < pNode->mNumChildren; ++i)
    processNode(pNode->mChildren[i], pScene, transform);
}

void Model::processMesh(aiMesh* pMesh, const aiScene* pScene) {
  mMeshes.emplace_back();
  mMeshes.back().setAABBMin(AItoGLMvec3(pMesh->mAABB.mMin));
  mMeshes.back().setAABBMax(AItoGLMvec3(pMesh->mAABB.mMax));
  mMeshes.back().setMatIndex(pMesh->mMaterialIndex);
  mMeshes.back().reserveVertices(pMesh->mNumVertices);
  for (uint i = 0; i < pMesh->mNumVertices; ++i) {
    Vertex v;

    v.pos.x = pMesh->mVertices[i].x;
    v.pos.y = pMesh->mVertices[i].y;
    v.pos.z = pMesh->mVertices[i].z;

    if (pMesh->HasTextureCoords(0)) {
      v.texCoord.x = pMesh->mTextureCoords[0][i].x;
      v.texCoord.y = 1 - pMesh->mTextureCoords[0][i].y;
    }
    else
      v.texCoord = glm::vec2(0.f, 0.f);

    mMeshes.back().addVertex(v);
  }

  mMeshes.back().reserveIndices(pMesh->mNumFaces * 3);
  for (uint i = 0; i < pMesh->mNumFaces; ++i) {
    aiFace face = pMesh->mFaces[i]; // A face will always have 3 vertices because we use aiProcess_Triangulate
    mMeshes.back().addTri({face.mIndices[0], face.mIndices[1], face.mIndices[2]});
  }
}

void Model::loadMaterials(const aiScene* pScene) {
  if (!pScene->HasMaterials()) return;

  mDiffuseMaps.reserve(pScene->mNumMaterials);

  for (uint i = 0; i < pScene->mNumMaterials; ++i) {
    aiMaterial* mat = pScene->mMaterials[i];
    // Base Colour if has no textures
    if (mat->GetTextureCount(aiTextureType_DIFFUSE) == 0) {
      aiColor4D colour(0.f,0.f,0.f,0.f);
      mat->Get(AI_MATKEY_COLOR_DIFFUSE, colour);
      // mDiffuseMaps.emplace_back(glm::vec4(colour.r, colour.g, colour.b, colour.a));
      mDiffuseMaps.emplace_back(Colour(ColourSpace::gamma, glm::vec3(colour.r, colour.g, colour.b)));
      continue;
    }
    // Texture
    for (uint j = 0; j < mat->GetTextureCount(aiTextureType_DIFFUSE); ++j) {
      aiString path;
      std::array<aiTextureMapMode, 3> mapModes;
      mat->GetTexture(aiTextureType_DIFFUSE, j, &path, nullptr, nullptr, nullptr, nullptr, mapModes.data());
      if (const aiTexture* embeddedTex = pScene->GetEmbeddedTexture(path.C_Str()))
        mDiffuseMaps.emplace_back(embeddedTex, mapModes);
      else
        mDiffuseMaps.emplace_back(mDirectory + '/' + std::string(path.C_Str()), mapModes);
    }
  }
}

glm::mat4 Model::AItoGLMmat4(const aiMatrix4x4& p) {
  return glm::transpose(glm::make_mat4(&p.a1));
}

glm::vec3 Model::AItoGLMvec3(const aiVector3D& p) {
  return glm::vec3(p.x, p.y, p.z);
}

glm::quat Model::AItoGLMquat(const aiQuaternion& p) {
  return glm::quat(p.w, p.x, p.y, p.z);
}


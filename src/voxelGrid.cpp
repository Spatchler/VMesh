#include "voxelGrid.hpp"

#define OGT_VOX_IMPLEMENTATION
#include <ogt_vox.h>

using namespace VMesh;

void VoxelGridMetadata::loadFromFile(std::ifstream& fin) {
  std::string str;
  std::streampos fPos = fin.tellg();
  fin.seekg(0);
  std::getline(fin, str);
  if (str != "VMESHU") throw std::invalid_argument("Incorrect file format");
  fin.read(reinterpret_cast<char*>(fileVersion.data()), 3);
  fin.read(reinterpret_cast<char*>(&resolution), 4);
  fin.read(reinterpret_cast<char*>(&paletteSize), 1);
  fin.read(reinterpret_cast<char*>(&voxelCount), 8);
  fin.seekg(fPos);
}

void VoxelGridMetadata::print() noexcept {
  std::println("File format: VMESHU uncompressed voxel data (vmu)");
  std::println("File version: {}.{}.{}", fileVersion[0], fileVersion[1], fileVersion[2]);
  std::println("Resolution: {}", resolution);
  std::println("Palette size: {}", paletteSize);
  std::println("Voxel count: {}", voxelCount);
}

void CompressedVoxelGridMetadata::loadFromFile(std::ifstream& fin) {
  std::string str;
  std::streampos fPos = fin.tellg();
  fin.seekg(0);
  std::getline(fin, str);
  if (str != "VMESHC") throw std::invalid_argument("Incorrect file format");
  fin.read(reinterpret_cast<char*>(fileVersion.data()), 3);
  fin.read(reinterpret_cast<char*>(&resolution), 4);
  fin.read(reinterpret_cast<char*>(&paletteSize), 1);
  fin.read(reinterpret_cast<char*>(&voxelCount), 8);
  fin.read(reinterpret_cast<char*>(&countsLen), 4);
  fin.seekg(fPos);
}

void CompressedVoxelGridMetadata::print() noexcept {
  std::println("File format: VMESHC compressed voxel data (vmc)");
  std::println("File version: {}.{}.{}", fileVersion[0], fileVersion[1], fileVersion[2]);
  std::println("Resolution: {}", resolution);
  std::println("Palette size: {}", paletteSize);
  std::println("Voxel count: {}", voxelCount);
  std::println("Number of runs for run length encoding: {}", countsLen);
}

VoxelGrid::VoxelGrid(uint pResolution, glm::vec3 pOrigin)
:mResolution(pResolution), mOrigin(pOrigin) {
  mLogStream = &mDefaultLogStream;
  mLogMutex = &mDefaultLogMutex;
  init();
}

void VoxelGrid::setOrigin(glm::vec3 pOrigin) {
  mOrigin = pOrigin;
}

glm::vec3 VoxelGrid::getOrigin() {
  return mOrigin;
}

void VoxelGrid::clear() {
  mVoxelCount = 0;
  std::fill(mVoxelData.begin(), mVoxelData.end(), 0);
}

void VoxelGrid::IntersectVoxelizeMesh(Mesh& pMesh, std::atomic<uint64_t>* pTrisComplete) {
  const std::vector<Vertex>& verts = pMesh.getVertices();
  const std::vector<uint>& indices = pMesh.getIndices();

  std::array<glm::vec3, 3> points;

  for (uint i = 0; i < pMesh.getTriCount(); ++i, ++*pTrisComplete) { // Every triangle
    // Add points to array
    for (uint j = 0; j < 3; ++j) points[j] = verts[indices[i*3+j]].pos - mOrigin;

    glm::vec3 minPoint = glm::min(points[0], glm::min(points[1], points[2]));
    glm::vec3 maxPoint = glm::max(points[0], glm::max(points[1], points[2]));

    minPoint = glm::floor(minPoint);
    maxPoint = glm::ceil(maxPoint);

    minPoint = glm::max(minPoint, glm::vec3(0));
    maxPoint = glm::min(maxPoint, glm::vec3(mResolution));

    for (glm::uvec3 pos = minPoint; pos.z <= maxPoint.z; ++pos.z) for (pos.y = minPoint.y; pos.y <= maxPoint.y; ++pos.y) for (pos.x = minPoint.x; pos.x <= maxPoint.x; ++pos.x) // Every block
      // if (!queryVoxel(pos)) if (triangleBoxIntersect(points, glm::vec3(pos) + 0.5f)) insert(pos);
      if (triangleBoxIntersect(points, glm::vec3(pos) + 0.5f)) insert(pos, 1);
  }
}

void VoxelGrid::IntersectVoxelizeModel(Model& pModel, std::atomic<uint64_t>* pTrisComplete) {
  for (uint i = 0; i < pModel.getNumMeshes(); ++i)
    IntersectVoxelizeMesh(pModel.getMesh(i), pTrisComplete);
}

bool VoxelGrid::triangleBoxIntersect(const std::array<glm::vec3, 3>& pTriPoints, const glm::vec3& pBoxOrigin) {
  // Translate triangle so box is center o
  glm::vec3 translatedTriPoint0 = pTriPoints[0] - pBoxOrigin;
  glm::vec3 translatedTriPoint1 = pTriPoints[1] - pBoxOrigin;
  glm::vec3 translatedTriPoint2 = pTriPoints[2] - pBoxOrigin;
  // Compute triangle edges
  glm::vec3 e0 = pTriPoints[1] - pTriPoints[0];
  glm::vec3 e1 = pTriPoints[2] - pTriPoints[1];
  glm::vec3 e2 = pTriPoints[0] - pTriPoints[2];
  glm::vec3 fe = glm::abs(e0);

  float min, max;

  if (axistestX01(translatedTriPoint0, translatedTriPoint2, e0.z, e0.y, fe.z, fe.y, min, max)) return false;
  if (axistestY02(translatedTriPoint0, translatedTriPoint2, e0.z, e0.x, fe.z, fe.x, min, max)) return false;
  if (axistestZ12(translatedTriPoint1, translatedTriPoint2, e0.y, e0.x, fe.y, fe.x, min, max)) return false;

  fe = glm::abs(e1);

  if (axistestX01(translatedTriPoint0, translatedTriPoint2, e1.z, e1.y, fe.z, fe.y, min, max)) return false;
  if (axistestY02(translatedTriPoint0, translatedTriPoint2, e1.z, e1.x, fe.z, fe.x, min, max)) return false;
  if (axistestZ0(translatedTriPoint0, translatedTriPoint1, e1.y, e1.x, fe.y, fe.x, min, max)) return false;

  fe = glm::abs(e2);

  if (axistestX2(translatedTriPoint0, translatedTriPoint1, e2.z, e2.y, fe.z, fe.y, min, max)) return false;
  if (axistestY1(translatedTriPoint0, translatedTriPoint1, e2.z, e2.x, fe.z, fe.x, min, max)) return false;
  if (axistestZ12(translatedTriPoint1, translatedTriPoint2, e2.y, e2.x, fe.y, fe.x, min, max)) return false;

  // Test x
  // findMinMax(translatedTriPoint0.x, translatedTriPoint1.x, translatedTriPoint2.x, min, max);
  // if (min > 0.5f || max < -0.5f) return false;
  // // Text y
  // findMinMax(translatedTriPoint0.y, translatedTriPoint1.y, translatedTriPoint2.y, min, max);
  // if (min > 0.5f || max < -0.5f) return false;
  // // Test z
  // findMinMax(translatedTriPoint0.z, translatedTriPoint1.z, translatedTriPoint2.z, min, max);
  // if (min > 0.5f || max < -0.5f) return false;

  // Test if the box intersects the plane of the triangle
  glm::vec3 triNormal = glm::cross(e0, e1);
  if (!planeBoxOverlap(triNormal, translatedTriPoint0)) return false;

  return true; // Box and triangle overlap
}

bool VoxelGrid::planeBoxOverlap(glm::vec3& pNormal, glm::vec3& pVert) {
  glm::vec3 vmin, vmax;
  float v;
  for (uint8_t i = 0; i <= 2; ++i) {
    v = pVert[i];
    if (pNormal[i] > 0.0f) {
      vmin[i] = -0.5f - v;
      vmax[i] =  0.5f - v;
    }
    else {
      vmin[i] =  0.5f - v;
      vmax[i] = -0.5f - v;
    }
  }
  if (glm::dot(pNormal, vmin) >  0.0f) return false;
  if (glm::dot(pNormal, vmax) >= 0.0f) return true;

  return false;
}

void VoxelGrid::findMinMax(float& a, float& b, float& c, float& pMin, float& pMax) {
  pMin = pMax = a;
  if (b < pMin) pMin = b;
  if (b > pMax) pMax = b;
  if (c < pMin) pMin = c;
  if (c > pMax) pMax = c;
}

bool VoxelGrid::axistestX01(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p0 = a*pTranslatedTriPoint0.y - b*pTranslatedTriPoint0.z;
  float p2 = a*pTranslatedTriPoint2.y - b*pTranslatedTriPoint2.z;
  if (p0 < p2) { pMin=p0; pMax=p2; } else { pMin=p2; pMax=p0; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

bool VoxelGrid::axistestX2(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint1, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p0 = a*pTranslatedTriPoint0.y - b*pTranslatedTriPoint0.z;
  float p1 = a*pTranslatedTriPoint1.y - b*pTranslatedTriPoint1.z;
  if (p0 < p1) { pMin=p0; pMax=p1; } else { pMin=p1; pMax=p0; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

bool VoxelGrid::axistestY02(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p0 = -a*pTranslatedTriPoint0.x + b*pTranslatedTriPoint0.z;
  float p2 = -a*pTranslatedTriPoint2.x + b*pTranslatedTriPoint2.z;
  if (p0 < p2) { pMin=p0; pMax=p2; } else { pMin=p2; pMax=p0; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

bool VoxelGrid::axistestY1(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint1, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p0 = -a*pTranslatedTriPoint0.x + b*pTranslatedTriPoint0.z;
  float p1 = -a*pTranslatedTriPoint1.x + b*pTranslatedTriPoint1.z;
  if (p0 < p1) { pMin=p0; pMax=p1; } else { pMin=p1; pMax=p0; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

bool VoxelGrid::axistestZ12(const glm::vec3& pTranslatedTriPoint1, const glm::vec3& pTranslatedTriPoint2, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p1 = a*pTranslatedTriPoint1.x - b*pTranslatedTriPoint1.y;
  float p2 = a*pTranslatedTriPoint2.x - b*pTranslatedTriPoint2.y;
  if (p2 < p1) { pMin=p2; pMax=p1; } else { pMin=p1; pMax=p2; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

bool VoxelGrid::axistestZ0(const glm::vec3& pTranslatedTriPoint0, const glm::vec3& pTranslatedTriPoint1, float a, float b, float fa, float fb, float& pMin, float& pMax) {
  float p0 = a*pTranslatedTriPoint0.x - b*pTranslatedTriPoint0.y;
  float p1 = a*pTranslatedTriPoint1.x - b*pTranslatedTriPoint1.y;
  if (p0 < p1) { pMin=p0; pMax=p1; } else { pMin=p1; pMax=p0; }
  float rad = fa * 0.5f + fb * 0.5f;
  if (pMin > rad || pMax < -rad) return true;
  return false;
}

void VoxelGrid::DDAvoxelizeMesh(Mesh& pMesh, const glm::mat4& pTransform, std::atomic<uint64_t>* pTrisComplete, float pAddColourDistance, bool pCreatePalette, Texture* pTex) {
  const std::vector<Vertex>& verts = pMesh.getVertices();
  const std::vector<uint>& indices = pMesh.getIndices();

  for (uint i = 0; i < pMesh.getTriCount(); ++i) {
    std::array<Vertex, 3> points;

    bool xp = true, xn = true;
    bool yp = true, yn = true;
    bool zp = true, zn = true;

    for (uint8_t j = 0; j < 3; ++j) {
      points[j] = verts[indices[i*3+j]];
      points[j].pos = glm::vec3(pTransform * glm::vec4(points[j].pos, 1.f));
      points[j].pos -= mOrigin;
      xp = xp && points[j].pos.x > mResolution;
      xn = xn && points[j].pos.x < 0;
      yp = yp && points[j].pos.y > mResolution;
      yn = yn && points[j].pos.y < 0;
      zp = zp && points[j].pos.z > mResolution;
      zn = zn && points[j].pos.z < 0;
    }

    // Check if all points are to one side
    if (xp || xn || yp || yn || zp || zn) return;

    DDAvoxelizeTriangle(points, pAddColourDistance, pCreatePalette, pTex);
    ++*pTrisComplete;
  }
}

void VoxelGrid::DDAvoxelizeModel(Model& pModel, std::atomic<uint64_t>* pTrisComplete, bool pColoured, bool pCreatePalette, float pAddColourDistance) {
  // Get smallest and largest positions in each axis of all vertices of all meshes of all nodes in the model scene
  glm::vec3 smallest = glm::vec3(std::numeric_limits<float>::infinity());
  glm::vec3 largest = glm::vec3(-std::numeric_limits<float>::infinity());
  for (uint i = 0; i < pModel.getNumNodes(); ++i) {
    ModelNode& node {pModel.getNode(i)};
    for (uint mi: node.mMeshIndices) {
      Mesh& m {pModel.getMesh(mi)};
      // smallest = glm::min(smallest, node.mTransform * m.getAABBMin());
      // largest = glm::max(largest, node.mTransform * m.getAABBMax());
      const std::vector<Vertex>& verts {m.getVertices()};
      for (const Vertex& vert: verts) {
        glm::vec3 v {node.mTransform * glm::vec4(vert.pos, 1.f)};
        smallest = glm::min(smallest, v);
        largest = glm::max(largest, v);
      }
    }
  }

  // Create transformation matrix to fit model inside the grid
  glm::mat4 vertexTransform(1.0f);
  {
    glm::mat4& m {vertexTransform};

    if (mScaleMode == ScaleMode::stretch)
      m = glm::scale(m, glm::vec3(mResolution-1, mResolution-1, mResolution-1) / (largest + (glm::vec3(0, 0, 0) - smallest)) );
    else if (mScaleMode == ScaleMode::proportional) {
      glm::vec3 vec(glm::vec3(mResolution-1, mResolution-1, mResolution-1) / (largest + (glm::vec3(0, 0, 0) - smallest)));
      float v = std::min(vec.x, std::min(vec.y, vec.z));
      m = glm::scale(m, {v, v, v});
    }
    m = glm::translate(m, glm::vec3(0, 0, 0) - smallest);
  }
  
  // Voxelize all meshes of all nodes
  for (uint i = 0; i < pModel.getNumNodes(); ++i) {
    ModelNode& node {pModel.getNode(i)};
    for (uint mi: node.mMeshIndices) {
      Mesh& m {pModel.getMesh(mi)};
      Texture* t {pColoured ? &pModel.getDiffuseMap(m.getMatIndex()) : nullptr};
      DDAvoxelizeMesh(m, vertexTransform * node.mTransform, pTrisComplete, pAddColourDistance, pCreatePalette, t);
    }
  }
}

void VoxelGrid::writeToFile(std::string pPath) {
  pPath.append(".vmu");

  std::ofstream fout;
  fout.open(pPath, std::ios::out | std::ios::binary);
  if (!fout.is_open()) throw std::runtime_error("Could not open output file");

  // Header
  fout << "VMESHU\n";
  std::array<uint8_t, 3> fileVersion {1,0,0};
  fout.write(reinterpret_cast<char*>(fileVersion.data()), 3);

  writeMetaData(fout);

  fout.write(reinterpret_cast<char*>(mVoxelData.data()), mVoxelData.size());

  fout.close();
}

void VoxelGrid::writeToFileCompressed(std::string pPath, CompressedVoxelData_t& compressedData) {
  pPath.append(".vmc");

  std::ofstream fout;
  fout.open(pPath, std::ios::out | std::ios::binary);
  if (!fout.is_open()) throw std::runtime_error("Could not open output file");

  // Header
  fout << "VMESHC\n";
  std::array<uint8_t, 3> fileVersion {1,0,0};
  fout.write(reinterpret_cast<char*>(fileVersion.data()), 3);

  writeMetaData(fout);

  uint32_t countsLen = compressedData.first.size();
  fout.write(reinterpret_cast<char*>(&countsLen), sizeof(uint32_t));

  fout.write(reinterpret_cast<char*>(compressedData.first.data()), compressedData.first.size() * sizeof(uint8_t));

  fout.write(reinterpret_cast<char*>(compressedData.second.data()), compressedData.second.size() * sizeof(uint64_t));

  fout.close();
}

void VoxelGrid::loadFromFile(const std::string& pPath) {
  // Open file
  std::ifstream fin;
  fin.open(pPath, std::ios::binary | std::ios::in);
  if (!fin.is_open()) throw std::runtime_error("Could not open input file");

  std::string str;
  std::getline(fin, str);
  if (str != "VMESHU") throw std::invalid_argument("Invalid voxel grid file");
  std::array<uint8_t, 3> fileVersion;
  fin.read(reinterpret_cast<char*>(fileVersion.data()), 3);
  if (fileVersion[0] == 1 && fileVersion[1] == 0 && fileVersion[2] == 0) throw std::invalid_argument("Invalid voxel grid file version");

  readMetaData(fin);

  init();
  
  // Load
  fin.read(reinterpret_cast<char*>(mVoxelData.data()), mVolume);

  fin.close();
}

void VoxelGrid::loadFromFileCompressed(const std::string& pPath) {
  // Open file
  std::ifstream fin;
  fin.open(pPath, std::ios::binary | std::ios::in);
  if (!fin.is_open()) throw std::runtime_error("Could not open input file");

  std::string str;
  std::getline(fin, str);
  if (str != "VMESHC") throw std::invalid_argument("Invalid voxel grid file");
  std::array<uint8_t, 3> fileVersion;
  fin.read(reinterpret_cast<char*>(fileVersion.data()), 3);
  if (fileVersion[0] == 1 && fileVersion[1] == 0 && fileVersion[2] == 0) throw std::invalid_argument("Invalid voxel grid file version");

  readMetaData(fin);

  // Read counts len
  uint32_t countsLen;
  fin.read(reinterpret_cast<char*>(&countsLen), sizeof(uint32_t));

  init();

  // Load
  std::vector<uint8_t> values;
  values.resize(countsLen);
  fin.read(reinterpret_cast<char*>(values.data()), countsLen * sizeof(uint8_t));

  std::vector<uint64_t> counts;
  counts.resize(countsLen);
  fin.read(reinterpret_cast<char*>(counts.data()), countsLen * sizeof(uint64_t));

  uint64_t index = 0;
  for (uint i = 0; i < countsLen; ++i) {
    const uint8_t& value = values[i];
    const uint64_t& count = counts[i];
    if (value != 0) for (uint64_t j = 0; j < count; ++j) insert(index + j, value);
    index += count;
  }

  fin.close();
}

void VoxelGrid::loadFromVoxFile(const std::filesystem::path& pPath) {
  // Timer timer;

  // Open file
  std::ifstream fin;
  fin.open(pPath, std::ios::binary | std::ios::in | std::ios::ate);
  if (!fin.is_open()) throw std::runtime_error("Could not open input file");
  std::streamsize bufferSize = fin.tellg();
  fin.seekg(0, std::ios::beg);
  std::vector<uint8_t> buffer(bufferSize);
  if (!fin.read(reinterpret_cast<char*>(buffer.data()), bufferSize)) throw std::runtime_error("Could not read input file");
  fin.close();

  // Read data
  // const ogt_vox_scene* scene = ogt_vox_read_scene_with_flags(buffer.data(), bufferSize, k_read_scene_flags_groups);
  const ogt_vox_scene* scene = ogt_vox_read_scene(buffer.data(), bufferSize);
  buffer.clear();

  // Create palette
  for (uint i = 1; i < 256; ++i) {
    glm::vec3 c;
    c.x = scene->palette.color[i].r / 255.f;
    c.y = scene->palette.color[i].g / 255.f;
    c.z = scene->palette.color[i].b / 255.f;
    mPalette.addColour(c, -1);
  }

  // std::println("Vox scene contains {} layers, {} groups, {} instances and {} models", scene->num_layers, scene->num_groups, scene->num_instances, scene->num_models);
  // std::println("Vox scene contains {} instances of {} models", scene->num_instances, scene->num_models);

  // // Calculate group transforms
  // std::vector<glm::mat4> groupTransforms(scene->num_groups);
  // for (uint g = 0; g < scene->num_groups; ++g) {
  //   const ogt_vox_group& group = scene->groups[g];
  //   // if (group.hidden) continue;
  //   glm::mat4& t = groupTransforms[g];
  //   t = glm::mat4(1.0f);
  //   ogt_vox_transform ogtt = ogt_vox_transform_get_identity();

  //   // Get parent transforms
  //   std::vector<uint> groupIndices;
  //   groupIndices.push_back(g);
  //   for (uint i = group.parent_group_index; i != k_invalid_group_index; i = scene->groups[i].parent_group_index)
  //     groupIndices.push_back(i);

  //   // Combine parent transforms in reverse order
  //   for (uint i = 0; i < groupIndices.size(); ++i) {
  //     const ogt_vox_transform& transform = scene->groups[groupIndices[i]].transform;
  //     ogtt = ogt_vox_transform_multiply(ogtt, transform);
  //     t *= glm::make_mat4(&transform.m00);
  //   }
  // }

  // Calculate largest voxel position
  glm::vec3 maxPos(0.f), minPos(std::numeric_limits<float>::infinity());
  for (uint i = 0; i < scene->num_instances; ++i) {
    const ogt_vox_instance& instance = scene->instances[i];

    // Skip if hidden
    if (instance.hidden || scene->groups[instance.group_index].hidden || (instance.layer_index != k_invalid_layer_index && scene->layers[instance.layer_index].hidden)) continue;

    // Apply transform to largest and smallest voxel positions to find largest
    const ogt_vox_model* model = scene->models[instance.model_index];
    // glm::mat4 transform = glm::make_mat4(&instance.transform.m00) * groupTransforms[instance.group_index];
    glm::mat4 transform = glm::make_mat4(&instance.transform.m00);
    glm::vec3 pivot = glm::vec3(model->size_x / 2u, model->size_y / 2u, model->size_z / 2u);
    glm::vec3 a = transform * glm::vec4(-pivot, 1.f);
    glm::vec3 b = transform * glm::vec4(glm::vec3(model->size_x, model->size_y, model->size_z) - pivot, 1.f);
    maxPos = glm::max(maxPos, glm::max(a, b));
    minPos = glm::min(minPos, glm::min(a, b));
  }

  // Calculate required resolution and init grid
  maxPos -= minPos;
  for (mResolution = 1; mResolution < std::max(maxPos.x, std::max(maxPos.y, maxPos.z)); mResolution <<= 1) {}
  // std::println("Voxel grid using resolution: {}", mResolution);
  init();

  // Combine instances
  // std::print("Combining instances [ 0 / {} ]", scene->num_instances);
  std::cout << std::flush;
  for (uint i = 0; i < scene->num_instances; ++i) {
    const ogt_vox_instance& instance = scene->instances[i];

    // Skip if hidden
    if (instance.hidden || scene->groups[instance.group_index].hidden || ((instance.layer_index != k_invalid_layer_index) && scene->layers[instance.layer_index].hidden)) continue;
 
    const ogt_vox_model* m = scene->models[instance.model_index];
    // glm::mat4 transform = instance.group_index == 0 ? glm::make_mat4(&instance.transform.m00) : glm::make_mat4(&instance.transform.m00) * groupTransforms[instance.group_index];
    glm::mat4 transform = glm::make_mat4(&instance.transform.m00);
    glm::vec3 pivot(m->size_x / 2u, m->size_y / 2u, m->size_z / 2u);

    // Add to grid
    for (glm::uvec3 i(0); i.z < m->size_z; ++i.z) for (i.y = 0; i.y < m->size_y; ++i.y) for (i.x = 0; i.x < m->size_x; ++i.x) {
      const uint8_t& v = m->voxel_data[i.x + (i.y * m->size_x) + (i.z * m->size_x * m->size_y)];
      if (!v) continue; // Skip for air
      glm::vec3 p = glm::vec3(i) + glm::vec3(0.5f) - pivot;
      p = transform * glm::vec4(p.x, p.y, p.z, 1.f);
      p -= minPos;

      if ((p.x < 0.f) || (p.y < 0.f) || (p.z < 0.f)) continue;
      if ((p.x >= mResolution) || (p.y >= mResolution) || (p.z >= mResolution)) continue;
      insert({p.y, p.z, p.x}, v);
    }

    // std::print("\rCombining instances [ {} / {} ]", i+1, scene->num_instances);
    std::cout << std::flush;
  }
  // std::println("\e[2K\rCombining instances done");

  ogt_vox_destroy_scene(scene);

  // std::println("Loading vox file took: {}", timer.getTime());
}

void VoxelGrid::setLogStream(std::ostream* pStream, std::mutex* pMutex) {
  if (!pMutex) mLogMutex = &mDefaultLogMutex;
  else         mLogMutex = pMutex;
  mLogStream = pStream;
}

void VoxelGrid::setUseMatrixBarycentricCompute(bool pState) {
  mIsUseMatrixBarycentricComp = pState;
}

void VoxelGrid::setScaleMode(ScaleMode pScaleMode) {
  mScaleMode = pScaleMode;
}

void VoxelGrid::insert(uint64_t pIndex, uint8_t pCol) {
  if (pIndex >= mVoxelData.size()) return;
  uint8_t& v = mVoxelData.at(pIndex);
  if (v == 0 && pCol != 0) ++mVoxelCount;
  else if (v == 0 && pCol == 0) --mVoxelCount;
  v = pCol;
}

void VoxelGrid::insert(const glm::uvec3& pPos, uint8_t pCol) {
  insert(zorder(pPos), pCol);
}

void VoxelGrid::DDAvoxelizeTriangle(std::array<Vertex, 3> pVerts, float pAddColourDistance, bool pCreatePalette, Texture* pTex) {
  // Check if all points are the same
  if (glm::floor(pVerts[0].pos) == glm::floor(pVerts[1].pos) && glm::floor(pVerts[0].pos) == glm::floor(pVerts[2].pos)) {

    uint8_t col = 1;
    if (pTex != nullptr) {
      if (pCreatePalette) col = mPalette.addColour(pTex->sample(pVerts[0].texCoord), pAddColourDistance) + 1;
      else col = mPalette.getClosestColour(pTex->sample(pVerts[0].texCoord)) + 1;
    }

    insert(glm::floor(pVerts[0].pos), col);
    return;
  }

  // Find dominant axis
  // glm::vec3 minPoint = glm::min(pVerts[0].pos, glm::min(pVerts[1].pos, pVerts[2].pos));
  // glm::vec3 maxPoint = glm::max(pVerts[0].pos, glm::max(pVerts[1].pos, pVerts[2].pos));
  // glm::vec3 boxSize = maxPoint - minPoint;

  glm::vec3 normal = glm::cross(pVerts[1].pos - pVerts[0].pos, pVerts[2].pos - pVerts[0].pos);
  glm::vec3 absNormal = glm::abs(normal);

  uint8_t dominantAxisIndex = 0;
  if ((absNormal.x <= absNormal.y) && (absNormal.x <= absNormal.z))      dominantAxisIndex = 0;
  else if ((absNormal.y <= absNormal.x) && (absNormal.y <= absNormal.z)) dominantAxisIndex = 1;
  else if ((absNormal.z <= absNormal.x) && (absNormal.z <= absNormal.y)) dominantAxisIndex = 2;
  // if ((boxSize.x >= boxSize.y) && (boxSize.x >= boxSize.z))      dominantAxisIndex = 0;
  // else if ((boxSize.y >= boxSize.x) && (boxSize.y >= boxSize.z)) dominantAxisIndex = 1;
  // else if ((boxSize.z >= boxSize.x) && (boxSize.z >= boxSize.y)) dominantAxisIndex = 2;
  std::array<uint8_t, 2> nonDominantAxisIndices;
  nonDominantAxisIndices[0] = (dominantAxisIndex + 1) % 3;
  nonDominantAxisIndices[1] = (dominantAxisIndex + 2) % 3;

  // Sort by dominant axis
  if (pVerts[0].pos[dominantAxisIndex] > pVerts[1].pos[dominantAxisIndex]) std::swap(pVerts[0], pVerts[1]);
  if (pVerts[1].pos[dominantAxisIndex] > pVerts[2].pos[dominantAxisIndex]) std::swap(pVerts[1], pVerts[2]);
  if (pVerts[0].pos[dominantAxisIndex] > pVerts[1].pos[dominantAxisIndex]) std::swap(pVerts[0], pVerts[1]);

  // Calculate direction and inverse for lines
  glm::vec3 lhDir = pVerts[2].pos - pVerts[0].pos;
  glm::vec3 lhDirInv = 1.f/lhDir;

  glm::vec3 lmDir = pVerts[1].pos - pVerts[0].pos;
  glm::vec3 lmDirInv = 1.f/lmDir;

  glm::vec3 mhDir = pVerts[2].pos - pVerts[1].pos;
  glm::vec3 mhDirInv = 1.f/mhDir;

  Triangle tri { pVerts, normal, absNormal, glm::mat3(1.f) };

  // Calculate barycentric matrix
  if (mIsUseMatrixBarycentricComp) {
    const glm::vec3& A { pVerts[0].pos }, B { pVerts[1].pos }, C { pVerts[2].pos };
    glm::vec2 a2d, b2d, c2d, p2d;
    if (absNormal.x >= absNormal.y && absNormal.x >= absNormal.z) {
      a2d = glm::vec2(A.y, A.z); b2d = glm::vec2(B.y, B.z); c2d = glm::vec2(C.y, C.z);
    } else if (absNormal.y >= absNormal.x && absNormal.y >= absNormal.z) {
      a2d = glm::vec2(A.x, A.z); b2d = glm::vec2(B.x, B.z); c2d = glm::vec2(C.x, C.z);
    } else {
      a2d = glm::vec2(A.x, A.y); b2d = glm::vec2(B.x, B.y); c2d = glm::vec2(C.x, C.y);
    }
    tri.barycentricMat = glm::inverse(glm::mat3(
      glm::vec3(a2d.x, a2d.y, 1.0f),
      glm::vec3(b2d.x, b2d.y, 1.0f),
      glm::vec3(c2d.x, c2d.y, 1.0f)
    ));
  }

  // Iterate over along the dominant axis traversing between the two lines
  for (float dominantAxisValue = std::max(0.f, pVerts[0].pos[dominantAxisIndex]); dominantAxisValue <= std::min(static_cast<float>(mResolution), pVerts[2].pos[dominantAxisIndex]); ++dominantAxisValue) {
    glm::vec3* l1Dir = &lmDir;
    glm::vec3* l1DirInv = &lmDirInv;
    glm::vec3* l2Dir = &lhDir;
    glm::vec3* l2DirInv = &lhDirInv;
    if ((pVerts[1].pos[dominantAxisIndex] < dominantAxisValue) || (lmDir[dominantAxisIndex] == 0)) {
      l1Dir = &mhDir;
      l1DirInv = &mhDirInv;
    }

    glm::vec2 l1Pos;
    glm::vec2 l2Pos;

    // TODO: Use last save second intersection positions for the next iteration
    
    // L2
    // Normal plane
    float t = (dominantAxisValue - pVerts[0].pos[dominantAxisIndex]) * (*l2DirInv)[dominantAxisIndex];
    glm::vec2 l2Posa = glm::vec2(pVerts[0].pos[nonDominantAxisIndices[0]], pVerts[0].pos[nonDominantAxisIndices[1]]) // Origin
                      + t * glm::vec2((*l2Dir)[nonDominantAxisIndices[0]], (*l2Dir)[nonDominantAxisIndices[1]]);
    // Next plane
    t = (std::min(dominantAxisValue + 1, pVerts[2].pos[dominantAxisIndex]) - pVerts[0].pos[dominantAxisIndex]) * (*l2DirInv)[dominantAxisIndex];
    glm::vec2 l2Posb = glm::vec2(pVerts[0].pos[nonDominantAxisIndices[0]], pVerts[0].pos[nonDominantAxisIndices[1]]) // Origin
                      + t * glm::vec2((*l2Dir)[nonDominantAxisIndices[0]], (*l2Dir)[nonDominantAxisIndices[1]]);

    if ((pVerts[1].pos[dominantAxisIndex] >= dominantAxisValue) && (pVerts[1].pos[dominantAxisIndex] <= dominantAxisValue + 1)) {
      l1Pos = glm::vec2(pVerts[1].pos[nonDominantAxisIndices[0]], pVerts[1].pos[nonDominantAxisIndices[1]]);

      // Choose which has the greatest length
      if (glm::length(l2Posa - l1Pos) >= glm::length(l2Posb - l1Pos)) l2Pos = l2Posa;
      else                                                            l2Pos = l2Posb;
    }
    else {
      // L1
      // Normal plane
      t = (dominantAxisValue - pVerts[1].pos[dominantAxisIndex]) * (*l1DirInv)[dominantAxisIndex];
      glm::vec2 l1Posa = glm::vec2(pVerts[1].pos[nonDominantAxisIndices[0]], pVerts[1].pos[nonDominantAxisIndices[1]]) // Origin
                        + t * glm::vec2((*l1Dir)[nonDominantAxisIndices[0]], (*l1Dir)[nonDominantAxisIndices[1]]);
      // Next plane
      t = (std::min(dominantAxisValue + 1, pVerts[2].pos[dominantAxisIndex]) - pVerts[1].pos[dominantAxisIndex]) * (*l1DirInv)[dominantAxisIndex];
      glm::vec2 l1Posb = glm::vec2(pVerts[1].pos[nonDominantAxisIndices[0]], pVerts[1].pos[nonDominantAxisIndices[1]]) // Origin
                        + t * glm::vec2((*l1Dir)[nonDominantAxisIndices[0]], (*l1Dir)[nonDominantAxisIndices[1]]);

      // Choose which has the greatest length
      if (glm::length(l2Posa - l1Posa) >= glm::length(l2Posb - l1Posa)) l2Pos = l2Posa;
      else                                                              l2Pos = l2Posb;

      if (glm::length(l2Pos - l1Posa) >= glm::length(l2Pos - l1Posb)) l1Pos = l1Posa;
      else                                                            l1Pos = l1Posb;
    }

    // TODO: This could be optimized by mixing it in rahter than just doing it after
    uint index = 4;
    if ((pVerts[0].pos[dominantAxisIndex] >= dominantAxisValue) && (pVerts[0].pos[dominantAxisIndex] <= dominantAxisValue + 1))
      index = 0;
    if ((pVerts[2].pos[dominantAxisIndex] >= dominantAxisValue) && (pVerts[2].pos[dominantAxisIndex] <= dominantAxisValue + 1))
      index = 2;
    if (index != 4) {
      glm::vec2 v2(pVerts[index].pos[nonDominantAxisIndices[0]], pVerts[index].pos[nonDominantAxisIndices[1]]);
      if (glm::length(l2Pos - v2) >= glm::length(l2Pos - l1Pos))      l1Pos = v2;
      else if (glm::length(l1Pos - v2) >= glm::length(l1Pos - l2Pos)) l2Pos = v2;
    }

    glm::vec2 dir = l2Pos - l1Pos; // Dir from l1 to l2 intersection pPoints
    glm::vec2 dirInv = 1.f/dir;
    
    drawLine2(dominantAxisIndex, dominantAxisValue, l1Pos, l2Pos, dir, dirInv, pCreatePalette, pAddColourDistance, pTex, tri);
  }
}

bool VoxelGrid::isOctreeOctantAllSame(const uint64_t& pIndex, uint pSize) {
  if (pSize <= 1) return true;
  uint64_t d = queryVoxelData(pIndex);
  d &= d << 8;
  d &= d << 16;
  d &= d << 32;
  uint64_t s = pIndex + pSize * pSize * pSize;
  for (uint64_t i = pIndex; i < s; i += 8)
    if (*reinterpret_cast<uint64_t*>(&mVoxelData.at(i)) != d) return false;
  return true;
}

uint64_t VoxelGrid::getVoxelCount() {
  return mVoxelCount;
}

uint64_t VoxelGrid::getVolume() {
  return mVolume;
}

uint VoxelGrid::getResolution() {
  return mResolution;
}

float VoxelGrid::getMaxDepth() {
  return mMaxDepth;
}

uint8_t VoxelGrid::queryVoxelData(uint64_t pIndex) {
  return mVoxelData.at(pIndex);
}

uint8_t VoxelGrid::queryVoxelData(const glm::uvec3& pPos) {
  return queryVoxelData(zorder(pPos));
}

const std::vector<uint8_t>& VoxelGrid::getVoxelData() {
  return mVoxelData;
}

CompressedVoxelData_t VoxelGrid::generateCompressedVoxelData(std::atomic<uint64_t>* pVoxelsComplete) {
  std::pair<std::vector<uint8_t>, std::vector<uint64_t>> counts;
  uint64_t count = 0;
  uint8_t value = 0;
  for (uint8_t i: mVoxelData) {
    if (i == value) {
      ++count;
      ++*pVoxelsComplete;
      continue;
    }
    counts.first.push_back(value);
    counts.second.push_back(count);
    value = i;
    count = 1;
    ++*pVoxelsComplete;
  }

  if (value) {
    counts.first.push_back(value);
    counts.second.push_back(count);
  }

  return counts;
}

void VoxelGrid::init() {
  uint64_t res = mResolution;
  mResolution2 = res * res;
  mVolume = mResolution2 * res;
  mMaxDepth = std::log2f(mResolution);

  mVoxelData.resize(mVolume, 0);
}

void VoxelGrid::writeMetaData(std::ofstream& pFout) {
  pFout.write(reinterpret_cast<char*>(&mResolution), sizeof(uint32_t));
  uint8_t paletteSize = mPalette.size();
  pFout.write(reinterpret_cast<char*>(&paletteSize), sizeof(uint8_t));
  pFout.write(reinterpret_cast<char*>(&mVoxelCount), sizeof(uint64_t));
}

void VoxelGrid::readMetaData(std::ifstream& pFin) {
  pFin.read(reinterpret_cast<char*>(&mResolution), sizeof(uint32_t));
  uint8_t paletteSize;
  pFin.read(reinterpret_cast<char*>(&paletteSize), sizeof(uint8_t));
  for (uint i = 0; i < paletteSize; ++i) mPalette.addColour(glm::vec3(0.f), -1);
  pFin.read(reinterpret_cast<char*>(&mVoxelCount), sizeof(uint64_t));
}

glm::vec3 VoxelGrid::computeBarycentric(const glm::vec3& pPoint, const Triangle& pTri) {
  if (mIsUseMatrixBarycentricComp) {
    glm::vec2 p2d;
    if (pTri.absNormal.x >= pTri.absNormal.y && pTri.absNormal.x >= pTri.absNormal.z) {
      p2d = glm::vec2(pPoint.y, pPoint.z);
    } else if (pTri.absNormal.y >= pTri.absNormal.x && pTri.absNormal.y >= pTri.absNormal.z) {
      p2d = glm::vec2(pPoint.x, pPoint.z);
    } else {
      p2d = glm::vec2(pPoint.x, pPoint.y);
    }
    glm::vec3 targetP = glm::vec3(p2d.x, p2d.y, 1.0f);
    glm::vec3 barycentric = pTri.barycentricMat * targetP;
    return barycentric;
  }

  // glm::vec3 barycentric;
  // // Tri 1
  // glm::vec3 e1 { pPoint - pTri.verts[1].pos };
  // glm::vec3 e2 { pPoint - pTri.verts[2].pos };
  // glm::vec3 normal { glm::cross(e1, e2) };
  // barycentric.x = 0.5f * glm::length(normal);
  // // Tri 2
  // e1 = pPoint - pTri.verts[0].pos;
  // e2 = pPoint - pTri.verts[2].pos;
  // normal = glm::cross(e1, e2);
  // barycentric.y = 0.5f * glm::length(normal);
  // // Divide by large tri area
  // e1 = pTri.verts[2].pos - pTri.verts[0].pos;
  // e2 = pTri.verts[1].pos - pTri.verts[0].pos;
  // normal = glm::cross(e1, e2);
  // float area = 0.5f * glm::length(normal);
  // barycentric.x /= area;
  // barycentric.y /= area;
  // barycentric.z = 1.f - barycentric.x - barycentric.y;
  // return barycentric;

  // Method 2

  // // Calculate the determinant (denominator) of the transformation matrix
  // double det { (pVerts[1].pos.y - pVerts[2].pos.y) * (pVerts[0].pos.x - pVerts[2].pos.x) + (pVerts[2].pos.x - pVerts[1].pos.x) * (pVerts[0].pos.y - pVerts[2].pos.y) };
  //
  // // Handle degenerate triangle case (vertices are collinear or identical)
  // if (det == 0.0) return glm::vec3(0);
  //
  // glm::vec3 barycentric;
  //
  // barycentric.x = ((pVerts[1].pos.y - pVerts[2].pos.y) * (pPoint.x - pVerts[2].pos.x) + (pVerts[2].pos.x - pVerts[1].pos.x) * (pPoint.y - pVerts[2].pos.y)) / det;
  // barycentric.y = ((pVerts[2].pos.y - pVerts[0].pos.y) * (pPoint.x - pVerts[2].pos.x) + (pVerts[0].pos.x - pVerts[2].pos.x) * (pPoint.y - pVerts[2].pos.y)) / det;
  // barycentric.z = 1.0 - barycentric.x - barycentric.y;

  // Method 3
  const glm::vec3& a { pTri.verts[0].pos }, b { pTri.verts[1].pos }, c { pTri.verts[2].pos };
  glm::vec3 v0 { c - a }, v1 { b - a }, v2 { pPoint - a };

  float dot00 { glm::dot(v0, v0) },
        dot01 { glm::dot(v0, v1) },
        dot02 { glm::dot(v0, v2) },
        dot11 { glm::dot(v1, v1) },
        dot12 { glm::dot(v1, v2) };

  float denom { dot00 * dot11 - dot01 * dot01 };

  // Handle degenerate triangles (area is zero)
  if (glm::abs(denom) < 1e-6f) return glm::vec3(1.f, 0.f, 0.f);

  float denomInv { 1.f / denom };

  glm::vec3 barycentric;
  barycentric.z = (dot11 * dot02 - dot01 * dot12) * denomInv;
  barycentric.y = (dot00 * dot12 - dot01 * dot02) * denomInv;
  barycentric.x = 1.0f - barycentric.y - barycentric.z;

  // Clamp if outside
  if (barycentric.x < 0) {
    float t { glm::dot(pPoint-pTri.verts[1].pos, pTri.verts[2].pos-pTri.verts[1].pos) / glm::dot(pTri.verts[2].pos-pTri.verts[1].pos, pTri.verts[2].pos-pTri.verts[1].pos) };
    t = std::clamp(t, 0.f, 1.f);
    barycentric = { 0.f, 1.f-t, t };
  }
  else if (barycentric.y < 0) {
    float t { glm::dot(pPoint-pTri.verts[2].pos, pTri.verts[0].pos-pTri.verts[2].pos) / glm::dot(pTri.verts[0].pos-pTri.verts[2].pos, pTri.verts[0].pos-pTri.verts[2].pos) };
    t = std::clamp(t, 0.f, 1.f);
    barycentric = { t, 0.f, 1.f-t };
  }
  else if (barycentric.z < 0) {
    float t { glm::dot(pPoint-pTri.verts[0].pos, pTri.verts[1].pos-pTri.verts[0].pos) / glm::dot(pTri.verts[1].pos-pTri.verts[0].pos, pTri.verts[1].pos-pTri.verts[0].pos) };
    t = std::clamp(t, 0.f, 1.f);
    barycentric = { 1.f-t, t, 0.f };
  }

  return barycentric;
}

glm::vec2 VoxelGrid::computeTexCoord(const glm::vec3& pPoint, const Triangle& pTri) {
  glm::vec3 barycentric { computeBarycentric(pPoint, pTri) };
  glm::vec2 texCoord;
  texCoord = barycentric.x * pTri.verts[0].texCoord;
  texCoord += barycentric.y * pTri.verts[1].texCoord;
  texCoord += barycentric.z * pTri.verts[2].texCoord;
  return texCoord;
}

uint8_t VoxelGrid::sample(const glm::vec3& pPoint, const Triangle& pTri, bool pCreatePalette, float pAddColourDistance, Texture* pTex) {
  uint8_t col {1};
  if (pTex != nullptr) {
    glm::vec2 texCoord { computeTexCoord(pPoint, pTri) };
    glm::vec4 sample { pTex->sample(texCoord) };
    if (sample.w == 0.f) return 0;
    // glm::vec2 texCoord = glm::vec2(pPoint.x, pPoint.z) / glm::vec2(mResolution);
    if (pCreatePalette) col = mPalette.addColour(glm::vec3(sample), pAddColourDistance) + 1;
    else col = mPalette.getClosestColour(glm::vec3(sample)) + 1;
  }
  return col;
}

void VoxelGrid::drawLine2(uint8_t pDominantAxisIndex, float pDominantAxisValue, const glm::vec2& pStart, const glm::vec2& pEnd, const glm::vec2& pDir, const glm::vec2& pDirInv, bool pCreatePalette, float pAddColourDistance, Texture* pTex, const Triangle& pTri) {
  // std::println("Started drawLine2");
  glm::vec3 v { toVec3(pDominantAxisValue, pStart.x, pStart.y, pDominantAxisIndex) };

  insert(v, sample(v, pTri, pCreatePalette, pAddColourDistance, pTex));

  glm::vec2 voxelPos { glm::floor(pStart) };

  while (  voxelPos != glm::floor(pEnd) &&
         !(voxelPos.x > mResolution && pDir.x > 0) &&
         !(voxelPos.x < 0 && pDir.x < 0) &&
         !(voxelPos.y > mResolution && pDir.y > 0) &&
         !(voxelPos.y < 0 && pDir.y < 0)) {
    // std::println("voxelPos: ({}, {}), l1Pos: ({}, {}), l2pos: ({}, {}), signDirInv: ({}, {})", voxelPos.x, voxelPos.y, pStart.x, pStart.y, pEnd.x, pEnd.y, glm::sign(pDirInv.x), glm::sign(pDirInv.y));
    float plane1 { voxelPos.x + std::max(0.f, glm::sign(pDirInv.x)) };
    float plane2 { voxelPos.y + std::max(0.f, glm::sign(pDirInv.y)) };

    if (plane1 == pEnd.x && plane2 == pEnd.y) { // If the destination point lies exactly on the planes we increment both x and y
      voxelPos += glm::sign(pDirInv);
      v = voxelPos == glm::floor(pEnd) ? toVec3(pDominantAxisValue, pEnd.x, pEnd.y, pDominantAxisIndex) : toVec3(pDominantAxisValue, voxelPos.x, voxelPos.y, pDominantAxisIndex);
      insert(v, sample(v, pTri, pCreatePalette, pAddColourDistance, pTex));
      break;
    }
    
    float t1 { (plane1 - pStart.x) * pDirInv.x };
    float t2 { (plane2 - pStart.y) * pDirInv.y };

    if (t1 < t2) voxelPos.x += glm::sign(pDirInv.x);
    else         voxelPos.y += glm::sign(pDirInv.y);

    v = voxelPos == glm::floor(pEnd) ? toVec3(pDominantAxisValue, pEnd.x, pEnd.y, pDominantAxisIndex) : toVec3(pDominantAxisValue, voxelPos.x, voxelPos.y, pDominantAxisIndex);
    insert(v, sample(v, pTri, pCreatePalette, pAddColourDistance, pTex));
  }

  // std::println("Started");
  // int steps;
  // steps = std::max(abs(pDir.x), abs(pDir.y));
  // std::println("Steps: {}, dir: {}, {}, ceil(dir): {}, {}", steps, pDir.x, pDir.y, abs(pDir.x), abs(pDir.y));
  // glm::vec2 incr = pDir / (float)steps;
  // glm::vec2 voxelPos = pStart;
  // for (uint i = 0; i < steps; ++i) {
  //   glm::vec3 v = toVec3(pDominantAxisValue, glm::floor(voxelPos.x), glm::floor(voxelPos.y), pDominantAxisIndex);
  //   // glm::vec3 v = toVec3(a, floor(voxelPos.x), floor(voxelPos.y), dominantAxisIndex);
  //   if (!mVoxelGrid[v.x][v.y][v.z]) {
  //     std::println("Inserting");
  //     insert(v, {glm::vec4(redValue, 0, pBlueValue, 0)});
  //     redValue += 0.1f;
  //     if (redValue > 1.f)
  //       redValue = 0.f;
  //     mVoxelGrid[v.x][v.y][v.z] = true;
  //   }
  //   voxelPos += incr;
  // }
  // std::println("pEnd: {}, {}", pEnd.x, pEnd.y);
  // glm::vec3 v = glm::floor(toVec3(pDominantAxisValue, pEnd.x, pEnd.y, pDominantAxisIndex));
  // if (!mVoxelGrid[v.x][v.y][v.z]) {
  //   ++mVoxelCount;
  //   insert(v, {glm::vec4(0, 0, 1, 0)});
  //   mVoxelGrid[v.x][v.y][v.z] = true;
  // }
  // std::println("Finished");
}

// TODO: This function needs to somehow take the non dominant axis indices to avoid recalculation
glm::vec3 VoxelGrid::toVec3(float a, float b, float c, uint8_t pDominantAxisIndex) {
  glm::vec3 v;
  v[pDominantAxisIndex] = a;
  v[(pDominantAxisIndex + 1) % 3] = b;
  v[(pDominantAxisIndex + 2) % 3] = c;
  return v;
}

uint64_t VoxelGrid::zorder(const glm::uvec3& pPos) {
  uint64_t x = pPos.x, y = pPos.y, z = pPos.z;
  static const uint64_t B[] = {0x00000000FF0000FF, 0x000000F00F00F00F,
                               0x00000C30C30C30C3, 0X0000249249249249};
  static const int S[] =  {16, 8, 4, 2}; 
  static const uint64_t MAXINPUT = 65536;

  assert( (x < MAXINPUT) && (y < MAXINPUT) && (z < MAXINPUT) );

  x = (x | (x << S[0])) & B[0];
  x = (x | (x << S[1])) & B[1];
  x = (x | (x << S[2])) & B[2];
  x = (x | (x << S[3])) & B[3];

  y = (y | (y << S[0])) & B[0];
  y = (y | (y << S[1])) & B[1];
  y = (y | (y << S[2])) & B[2];
  y = (y | (y << S[3])) & B[3];

  z = (z | (z <<  S[0])) & B[0];
  z = (z | (z <<  S[1])) & B[1];
  z = (z | (z <<  S[2])) & B[2];
  z = (z | (z <<  S[3])) & B[3];

  uint64_t result = x | (y << 1) | (z << 2);
  return result;
}


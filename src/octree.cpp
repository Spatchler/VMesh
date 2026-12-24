#include "octree.hpp"

using namespace VMesh;

void OctreeMetadata::loadFromFile(std::ifstream& fin) {
  std::string str;
  std::streampos fPos = fin.tellg(); // Save stream position
  fin.seekg(0);
  std::getline(fin, str);
  if (str != "VMESH8") throw std::invalid_argument("Incorrect file format");
  fin.read(reinterpret_cast<char*>(fileVersion.data()), 3);
  fin.read(reinterpret_cast<char*>(&resolution), 4);
  fin.read(reinterpret_cast<char*>(&paletteSize), 4);
  fin.read(reinterpret_cast<char*>(&numIndices), 4);
  fin.seekg(fPos); // Resest stream position
}

void OctreeMetadata::print() {
  std::println("File format: VMESH8 sparse voxel octree (vm8)");
  std::println("File version: {}.{}.{}", fileVersion[0], fileVersion[1], fileVersion[2]);
  std::println("Resolution: {}", resolution);
  std::println("Palette size: {}", paletteSize);
  std::println("Number of indices: {}", numIndices);
}

OctreeNodePalette::OctreeNodePalette(uint pSize) {
  for (uint i = 0; i <= pSize; ++i)
    mNodes.emplace_back(std::make_shared<OctreeNode>(std::numeric_limits<uint32_t>::max() - pSize + i));
}

void OctreeNodePalette::resize(uint pSize) {
  // mPalette.erase(mPalette.begin() + pSize + 1, mPalette.end());
  mNodes.resize(pSize + 1);
  for (uint i = 0; i <= pSize; ++i)
    mNodes[i]->index = std::numeric_limits<uint32_t>::max() - pSize + i + 1;
}

uint VMesh::toChildIndex(const glm::uvec3& pPos) {
  glm::tvec3<int, glm::packed_highp> localChildPos = {
    int(std::min(1.0, floor(pPos.x))),
    int(std::min(1.0, floor(pPos.y))),
    int(std::min(1.0, floor(pPos.z)))
  };
  return (localChildPos.x << 0) | (localChildPos.y << 1) | (localChildPos.z << 2); // Index in childIndices 0 - 7
}

glm::uvec3 VMesh::toChildPos(uint8_t pChildIndex) {
  glm::uvec3 pos;
  pos.x = 1 & pChildIndex;
  pos.y = ((1 << 1) & pChildIndex) != 0;
  pos.z = ((1 << 2) & pChildIndex) != 0;
  return pos;
}

Octree::Octree(uint pResolution, OctreeNodePalette* pPalette)
:mResolution(pResolution), mPalette(pPalette) {
}

Octree::Octree(Model& pModel, uint pResolution, uint pSubdivisionLevel, VoxelizationOptions& pVoxelizationOptions, std::shared_ptr<Palette> pPalette, std::shared_ptr<Tasks::Task>& pTask)
:mResolution(pResolution), mPalette(new OctreeNodePalette{255}) {
  uint subdivisionSize {pResolution >> pSubdivisionLevel};
  uint numSubdivisions {pResolution / subdivisionSize};
  numSubdivisions = numSubdivisions * numSubdivisions * numSubdivisions;
  uint subdimensions {1u << pSubdivisionLevel};
  uint subdivision {};

  pVoxelizationOptions.resolution = subdivisionSize;

  ColourVoxelGrid grid {subdivisionSize};
  grid.mPalette = pPalette;

  std::shared_ptr<Tasks::SpinnerTask> subdivisionTask {std::make_shared<Tasks::SpinnerTask>(std::format("Subdivision: 0/{}", numSubdivisions))};
  std::shared_ptr<Tasks::ProgressBarTask> voxelizingTask {std::make_shared<Tasks::ProgressBarTask>("Voxelizing", nullptr, 0, 30, 1)};
  std::shared_ptr<Tasks::ProgressBarTask> octreeTask {std::make_shared<Tasks::ProgressBarTask>("Generating SVO", nullptr, 0, 30, 7)};
  subdivisionTask->addSubTask(voxelizingTask);
  subdivisionTask->addSubTask(octreeTask);
  pTask->addSubTask(subdivisionTask);

  std::chrono::duration<double> totalVoxelizationTime, totalOctreeGenerationTime;
  Timer timer;

  for (glm::uvec3 o {0}; o.x < subdimensions; ++o.x) for (o.y = 0; o.y < subdimensions; ++o.y) for (o.z = 0; o.z < subdimensions; ++o.z, ++subdivision) {
    subdivisionTask->setName(std::format("Subdivision: {}/{}", subdivision+1, numSubdivisions));
    subdivisionTask->reset();
    voxelizingTask->reset();
    octreeTask->reset();
    subdivisionTask->begin();

    grid.clear();
    pVoxelizationOptions.origin = o * subdivisionSize;

    std::atomic<uint64_t> trisComplete {0ull};
    voxelizingTask->setCounter(&trisComplete);
    voxelizingTask->setTotal(pModel.getTriCount());
    voxelizingTask->begin();

    timer.start();
    grid.voxelizeModel(pModel, &trisComplete, pVoxelizationOptions);
    totalVoxelizationTime += timer.getTime();

    voxelizingTask->complete(true);

    if (grid.getVoxelCount() == 0) {
      octreeTask->begin();
      octreeTask->complete(true);
      subdivisionTask->complete(true);
      continue;
    }

    std::atomic<uint64_t> completedCount {0ull};
    octreeTask->setCounter(&completedCount);
    octreeTask->setTotal(grid.getMaxDepth() * grid.getVolume());
    octreeTask->begin();
    
    timer.start();
    Octree svo(grid, mPalette, &completedCount);
    attach(svo, pVoxelizationOptions.origin);
    totalOctreeGenerationTime += timer.getTime();

    octreeTask->complete(true);
    subdivisionTask->complete(true);
  }
  // mPalette->resize(pPalette->size() + 1);
}

Octree::Octree(ColourVoxelGrid& pGrid, OctreeNodePalette* pPalette, std::atomic<uint64_t>* pCompletedCount)
:mPalette(pPalette) {
  for (mResolution = 1; mResolution < pGrid.getResolution(); mResolution <<= 1) {}

  std::atomic<uint64_t> completedCount;
  if (pCompletedCount == nullptr)
    pCompletedCount = &completedCount;

  // Init palette
  // mPalette->resize(pGrid.mPalette.size());

  if (pGrid.getVoxelCount() == 0 || (pGrid.getVoxelCount() == pGrid.getVolume() && pGrid.isOctreeOctantAllSame(zorder(glm::uvec3(0)), mResolution))) {
    mNodes.emplace_back(mPalette->mNodes.at(pGrid.getVoxel(glm::uvec3(0))));
    *pCompletedCount += std::log2(mResolution) * pGrid.getVolume();
    return;
  }

  *pCompletedCount += pGrid.getVolume();
  
  std::queue<std::tuple<uint, glm::uvec3, uint>> queue;

  mNodes.emplace_back(std::make_shared<OctreeNode>());
  for (uint8_t i = 0; i < 8; ++i) queue.push({i, toChildPos(i) * (mResolution >> 1), mResolution >> 1});

  for (; !queue.empty(); queue.pop()) {
    uint               index = std::get<0>(queue.front());
    const glm::uvec3  origin = std::get<1>(queue.front());
    uint                size = std::get<2>(queue.front());

    if (pGrid.isOctreeOctantAllSame(zorder(origin), size)) {
      mNodes.at(index >> 3)->children[index & 0b111] = mPalette->mNodes.at(pGrid.getVoxel(origin));
      *pCompletedCount += std::log2(size) * size * size * size;
      continue;
    }

    size >>= 1;
    for (uint j = 0; j < 8; ++j)
      queue.push(std::make_tuple(mNodes.size() << 3 | j, origin + toChildPos(j) * size, size));
    std::shared_ptr<OctreeNode> n = std::make_shared<OctreeNode>();
    mNodes.emplace_back(n);
    mNodes.at(index >> 3)->children[index & 0b111] = n;
    *pCompletedCount += size * size * size << 3;
  }
}

void Octree::attach(Octree& pOctree, const glm::uvec3& pOrigin) {
  if (pOctree.getResolution() > mResolution) throw std::runtime_error("Can't attach a larger octree");
  glm::uvec3 o(0);
  uint size = mResolution;
  if (mNodes.size() == 0) mNodes.emplace_back(std::make_shared<OctreeNode>());
  std::shared_ptr<OctreeNode>* n = &mNodes.at(0);
  while ((size >>= 1) != (pOctree.getResolution() >> 1)) {
    uint i = toChildIndex((pOrigin - o) / size);
    o = toChildPos(i) * size;
    if (!(*n)->children[i]) (*n)->children[i] = std::make_shared<OctreeNode>();
    n = &(*n)->children[i];
  }
  *n = pOctree.mNodes.at(0);
}

std::vector<std::array<uint32_t, 8>> Octree::generateIndices() {
  if (!mNodes.size()) {
    std::vector<std::array<uint32_t, 8>> indices{{mPalette->mNodes.at(0)->index}};
    return indices;
  }

  std::vector<std::array<uint32_t, 8>> indices;
  std::vector<std::array<uint32_t*, 8>> arangement;
  std::queue<std::shared_ptr<OctreeNode>> queue;

  processNode(mNodes.at(0), arangement, queue); // Process root node
  
  for (; !queue.empty(); queue.pop())
    processNode(queue.front(), arangement, queue);

  indices.resize(arangement.size());
  for (uint i = 0; i < arangement.size(); ++i)
    for (uint j = 0; j < 8; ++j)
      indices[i][j] = *arangement[i][j];

  return indices;
}

uint Octree::getResolution() {
  return mResolution;
}

void Octree::write(std::string pPath, std::vector<std::array<uint32_t, 8>>& pIndices) {
  pPath.append(".vm8");

  std::ofstream fout;
  fout.open(pPath, std::ios::out | std::ios::binary);
  if (!fout.is_open()) throw std::runtime_error("Could not open output file");

  // Header
  fout << "VMESH8\n";
  std::array<uint8_t, 3> fileVersion { 1,0,0 };
  fout.write(reinterpret_cast<char*>(fileVersion.data()), 3);
  // Resolution
  fout.write(reinterpret_cast<char*>(&mResolution), sizeof(uint32_t));
  // Palette size
  uint32_t paletteSize = mPalette->size() - 1;
  fout.write(reinterpret_cast<char*>(&paletteSize), sizeof(uint32_t));
  // Indices
  uint32_t indicesSize = pIndices.size();
  fout.write(reinterpret_cast<char*>(&indicesSize), sizeof(uint32_t));
  fout.write(reinterpret_cast<char*>(pIndices.data()), pIndices.size() * 8ull * sizeof(uint32_t));

  fout.close();
}

void Octree::processNode(std::shared_ptr<OctreeNode> pNode, std::vector<std::array<uint32_t*, 8>>& pArangement, std::queue<std::shared_ptr<OctreeNode>>& pQueue) {
  pNode->index = pArangement.size();
  pArangement.emplace_back();
  for (uint i = 0; i < 8; ++i) {
    std::shared_ptr<OctreeNode> n = pNode->children[i] ? pNode->children[i] : mPalette->mNodes.at(0);
    pArangement.back()[i] = &n->index;
    if (n->index < std::numeric_limits<uint32_t>::max() - mPalette->size()) // Isnt leaf
      pQueue.push(n);
  }
}

BinaryOctree::BinaryOctree(uint pResolution)
:mResolution(pResolution), mPalette(new OctreeNodePalette{1}) {
}

BinaryOctree::BinaryOctree(Model& pModel, uint pResolution, uint pSubdivisionLevel, VoxelizationOptions& pVoxelizationOptions, std::shared_ptr<Tasks::Task>& pTask)
:mResolution(pResolution), mPalette(new OctreeNodePalette{1}) {
  uint subdivisionSize {pResolution >> pSubdivisionLevel};
  uint numSubdivisions {pResolution / subdivisionSize};
  numSubdivisions = numSubdivisions * numSubdivisions * numSubdivisions;
  uint subdimensions {1u << pSubdivisionLevel};
  uint subdivision {};

  pVoxelizationOptions.resolution = subdivisionSize;

  BinaryVoxelGrid grid {subdivisionSize};

  std::shared_ptr<Tasks::SpinnerTask> subdivisionTask {std::make_shared<Tasks::SpinnerTask>(std::format("Subdivision: 0/{}", numSubdivisions))};
  std::shared_ptr<Tasks::ProgressBarTask> voxelizingTask {std::make_shared<Tasks::ProgressBarTask>("Voxelizing", nullptr, 0, 30, 1)};
  std::shared_ptr<Tasks::ProgressBarTask> octreeTask {std::make_shared<Tasks::ProgressBarTask>("Generating SVO", nullptr, 0, 30, 7)};
  subdivisionTask->addSubTask(voxelizingTask);
  subdivisionTask->addSubTask(octreeTask);
  pTask->addSubTask(subdivisionTask);

  std::chrono::duration<double> totalVoxelizationTime, totalOctreeGenerationTime;
  Timer timer;

  for (glm::uvec3 o {0}; o.x < subdimensions; ++o.x) for (o.y = 0; o.y < subdimensions; ++o.y) for (o.z = 0; o.z < subdimensions; ++o.z, ++subdivision) {
    subdivisionTask->setName(std::format("Subdivision: {}/{}", subdivision+1, numSubdivisions));
    subdivisionTask->reset();
    voxelizingTask->reset();
    octreeTask->reset();
    subdivisionTask->begin();

    grid.clear();
    pVoxelizationOptions.origin = o * subdivisionSize;

    std::atomic<uint64_t> trisComplete {0ull};
    voxelizingTask->setCounter(&trisComplete);
    voxelizingTask->setTotal(pModel.getTriCount());
    voxelizingTask->begin();

    timer.start();
    grid.voxelizeModel(pModel, &trisComplete, pVoxelizationOptions);
    totalVoxelizationTime += timer.getTime();

    voxelizingTask->complete(true);

    if (grid.getVoxelCount() == 0) {
      octreeTask->begin();
      octreeTask->complete(true);
      subdivisionTask->complete(true);
      continue;
    }

    std::atomic<uint64_t> completedCount {0ull};
    octreeTask->setCounter(&completedCount);
    octreeTask->setTotal(grid.getMaxDepth() * grid.getVolume());
    octreeTask->begin();
    
    timer.start();
    BinaryOctree svo(grid, mPalette, &completedCount);
    attach(svo, pVoxelizationOptions.origin);
    totalOctreeGenerationTime += timer.getTime();

    octreeTask->complete(true);
    subdivisionTask->complete(true);
  }
  // mPalette->resize(pPalette->size() + 1);
}

BinaryOctree::BinaryOctree(BinaryVoxelGrid& pGrid, OctreeNodePalette* pPalette, std::atomic<uint64_t>* pCompletedCount)
:mPalette(pPalette) {
  for (mResolution = 1; mResolution < pGrid.getResolution(); mResolution <<= 1) {}

  std::atomic<uint64_t> completedCount;
  if (pCompletedCount == nullptr)
    pCompletedCount = &completedCount;

  // Init palette
  // mPalette->resize(pGrid.mPalette.size());

  if (pGrid.getVoxelCount() == 0 || (pGrid.getVoxelCount() == pGrid.getVolume() && pGrid.isOctreeOctantAllSame(zorder(glm::uvec3(0)), mResolution)) ) {
    mNodes.emplace_back(mPalette->mNodes.at(pGrid.getVoxel(glm::uvec3(0))));
    *pCompletedCount += std::log2(mResolution) * pGrid.getVolume();
    return;
  }

  *pCompletedCount += pGrid.getVolume();
  
  std::queue<std::tuple<uint, glm::uvec3, uint>> queue;

  mNodes.emplace_back(std::make_shared<OctreeNode>());
  for (uint8_t i = 0; i < 8; ++i) queue.push({i, toChildPos(i) * (mResolution >> 1), mResolution >> 1});

  for (; !queue.empty(); queue.pop()) {
    uint               index = std::get<0>(queue.front());
    const glm::uvec3  origin = std::get<1>(queue.front());
    uint                size = std::get<2>(queue.front());

    if (pGrid.isOctreeOctantAllSame(zorder(origin), size)) {
      mNodes.at(index >> 3)->children[index & 0b111] = mPalette->mNodes.at(pGrid.getVoxel(origin));
      *pCompletedCount += std::log2(size) * size * size * size;
      continue;
    }

    size >>= 1;
    for (uint j = 0; j < 8; ++j)
      queue.push(std::make_tuple(mNodes.size() << 3 | j, origin + toChildPos(j) * size, size));
    std::shared_ptr<OctreeNode> n = std::make_shared<OctreeNode>();
    mNodes.emplace_back(n);
    mNodes.at(index >> 3)->children[index & 0b111] = n;
    *pCompletedCount += size * size * size << 3;
  }
}

void BinaryOctree::attach(BinaryOctree& pOctree, const glm::uvec3& pOrigin) {
  if (pOctree.getResolution() > mResolution) throw std::runtime_error("Can't attach a larger octree");
  glm::uvec3 o(0);
  uint size = mResolution;
  if (mNodes.size() == 0) mNodes.emplace_back(std::make_shared<OctreeNode>());
  std::shared_ptr<OctreeNode>* n = &mNodes.at(0);
  while ((size >>= 1) != (pOctree.getResolution() >> 1)) {
    uint i = toChildIndex((pOrigin - o) / size);
    o = toChildPos(i) * size;
    if (!(*n)->children[i]) (*n)->children[i] = std::make_shared<OctreeNode>();
    n = &(*n)->children[i];
  }
  *n = pOctree.mNodes.at(0);
}

std::vector<std::array<uint32_t, 8>> BinaryOctree::generateIndices() {
  if (!mNodes.size()) {
    std::vector<std::array<uint32_t, 8>> indices{{mPalette->mNodes.at(0)->index}};
    return indices;
  }

  std::vector<std::array<uint32_t, 8>> indices;
  std::vector<std::array<uint32_t*, 8>> arangement;
  std::queue<std::shared_ptr<OctreeNode>> queue;

  processNode(mNodes.at(0), arangement, queue); // Process root node
  
  for (; !queue.empty(); queue.pop())
    processNode(queue.front(), arangement, queue);

  indices.resize(arangement.size());
  for (uint i = 0; i < arangement.size(); ++i)
    for (uint j = 0; j < 8; ++j)
      indices[i][j] = *arangement[i][j];

  return indices;
}

void BinaryOctree::write(std::string pPath, std::vector<std::array<uint32_t, 8>>& pIndices) {
  pPath.append(".vm8");

  std::ofstream fout;
  fout.open(pPath, std::ios::out | std::ios::binary);
  if (!fout.is_open()) throw std::runtime_error("Could not open output file");

  // Header
  fout << "VMESH8\n";
  std::array<uint8_t, 3> fileVersion { 1,0,0 };
  fout.write(reinterpret_cast<char*>(fileVersion.data()), 3);
  // Resolution
  fout.write(reinterpret_cast<char*>(&mResolution), sizeof(uint32_t));
  // Palette size
  uint32_t paletteSize = mPalette->size() - 1;
  fout.write(reinterpret_cast<char*>(&paletteSize), sizeof(uint32_t));
  // Indices
  uint32_t indicesSize = pIndices.size();
  fout.write(reinterpret_cast<char*>(&indicesSize), sizeof(uint32_t));
  fout.write(reinterpret_cast<char*>(pIndices.data()), pIndices.size() * 8ull * sizeof(uint32_t));

  fout.close();
}

void BinaryOctree::processNode(std::shared_ptr<OctreeNode> pNode, std::vector<std::array<uint32_t*, 8>>& pArangement, std::queue<std::shared_ptr<OctreeNode>>& pQueue) {
  pNode->index = pArangement.size();
  pArangement.emplace_back();
  for (uint i = 0; i < 8; ++i) {
    std::shared_ptr<OctreeNode> n = pNode->children[i] ? pNode->children[i] : mPalette->mNodes.at(0);
    pArangement.back()[i] = &n->index;
    if (n->index < std::numeric_limits<uint32_t>::max() - mPalette->size()) // Isnt leaf
      pQueue.push(n);
  }
}


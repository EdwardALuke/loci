//#############################################################################
//#
//# Copyright 2008-2025, Mississippi State University
//#
//# This file is part of the Loci Framework.
//#
//# The Loci Framework is free software: you can redistribute it and/or modify
//# it under the terms of the Lesser GNU General Public License as published by
//# the Free Software Foundation, either version 3 of the License, or
//# (at your option) any later version.
//#
//# The Loci Framework is distributed in the hope that it will be useful,
//# but WITHOUT ANY WARRANTY; without even the implied warranty of
//# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//# Lesser GNU General Public License for more details.
//#
//# You should have received a copy of the Lesser GNU General Public License
//# along with the Loci Framework.  If not, see <http://www.gnu.org/licenses>
//#
//#############################################################################

// Tests for store, storeVec, and multiStore instantiated with bool.
// std::vector<bool> is a packed bit container with no contiguous bool
// storage, so these tests exercise every communication and I/O path that
// stages container data in temporary buffers.

#include <Loci.h>
#include <distribute_io.h>
#include <multiStoreIO.h>
#include <mpi_containerIO.h>

#define DOCTEST_CONFIG_IMPLEMENT
#include <doctest.h>

#include <algorithm>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace Loci;

namespace {

  /// A non-contiguous domain so that interval handling is exercised.
  entitySet test_domain() {
    return entitySet(interval(10, 25)) + entitySet(interval(40, 44));
  }

  /// Deterministic mix of true and false values.
  bool pattern(int e, int j) {
    return ((e*7 + j*3) % 5) < 2;
  }

  /// Number of elements of each multiStore entity, including zero sizes.
  int multi_count(int e) {
    return e % 4;
  }

  void fill(store<bool> &s, const entitySet &dom) {
    s.allocate(dom);
    FORALL(dom, e) {
      s[e] = pattern(e, 0);
    } ENDFORALL;
  }

  void fill(storeVec<bool> &s, const entitySet &dom, int vs) {
    s.allocate(dom);
    s.setVecSize(vs);
    FORALL(dom, e) {
      for(int j = 0; j < vs; ++j)
        s[e][j] = pattern(e, j);
    } ENDFORALL;
  }

  void allocate_multi(multiStore<bool> &s, const entitySet &dom) {
    store<int> counts;
    counts.allocate(dom);
    FORALL(dom, e) {
      counts[e] = multi_count(e);
    } ENDFORALL;
    s.allocate(counts);
  }

  void fill(multiStore<bool> &s, const entitySet &dom) {
    allocate_multi(s, dom);
    FORALL(dom, e) {
      for(int j = 0; j < multi_count(e); ++j)
        s[e][j] = pattern(e, j);
    } ENDFORALL;
  }

  std::vector<bool> vector_value(int e) {
    std::vector<bool> v(multi_count(e) + 1);
    for(size_t j = 0; j < v.size(); ++j)
      v[j] = pattern(e, j);
    return v;
  }

  void fill(store<std::vector<bool> > &s, const entitySet &dom) {
    s.allocate(dom);
    FORALL(dom, e) {
      s[e] = vector_value(e);
    } ENDFORALL;
  }

  /// Pack dom of src into a buffer and unpack it into dst.
  void pack_round_trip(storeRepP src, storeRepP dst, const entitySet &dom) {
    int size = src->pack_size(dom);
    std::vector<unsigned char> buf(size);
    int loc = 0;
    src->pack(buf.data(), loc, size, dom);
    CHECK(loc == size);
    loc = 0;
    dst->unpack(buf.data(), loc, size, sequence(dom));
    CHECK(loc == size);
  }

  /// Distribution in which every owned entity's file number is the entity
  /// itself, as required by the fact_db based I/O routines.
  fact_db::distribute_infoP make_test_distribution(const entitySet &owned) {
    fact_db::distribute_infoP dist = new fact_db::distribute_info;
    dist->myid = MPI_rank;
    dist->isDistributed = 1;
    dist->my_entities = owned;
    dist->comp_entities = owned;
    dist->copy_total_size = 0;
    dist->xmit_total_size = 0;

    Map l2g;
    Map l2f;
    store<unsigned char> key_domain;
    l2g.allocate(owned);
    l2f.allocate(owned);
    key_domain.allocate(owned);
    FORALL(owned, e) {
      l2g[e] = e;
      l2f[e] = e;
      key_domain[e] = 0;
    } ENDFORALL;

    dist->l2g = l2g.Rep();
    dist->l2f = l2f.Rep();
    dist->key_domain = key_domain.Rep();
    return dist;
  }

  /// Owned entities on this rank; rank 0 owns everything so that file
  /// numbering matches the serial layout.
  entitySet owned_domain() {
    return MPI_rank == 0 ? test_domain() : EMPTY;
  }

  /// Contiguous slice of test_domain() owned by this rank, for the fact_db
  /// based I/O routines, which require every rank to own entities.
  entitySet sliced_domain() {
    const entitySet dom = test_domain();
    const int n = dom.size();
    const int lo = (n * MPI_rank) / MPI_processes;
    const int hi = (n * (MPI_rank + 1)) / MPI_processes;
    entitySet slice;
    int i = 0;
    FORALL(dom, e) {
      if(i >= lo && i < hi)
        slice += e;
      ++i;
    } ENDFORALL;
    return slice;
  }

  /// readContainerRAW partitions the file data across ranks, so check that
  /// the pieces read on each rank together cover dom exactly once.
  void check_read_partition(const entitySet &read, const entitySet &dom) {
    CHECK((read - dom) == EMPTY);
    int local = read.size(), total = 0;
    MPI_Allreduce(&local, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    CHECK(total == dom.size());
  }

  void remove_file(const std::string &filename) {
    MPI_Barrier(MPI_COMM_WORLD);
    if(MPI_rank == 0)
      std::remove(filename.c_str());
  }

} // namespace

TEST_CASE("scratchBuffer provides contiguous bool storage") {
  scratchBuffer<bool> buf(5);
  CHECK(buf.size() == 5);
  for(size_t i = 0; i < buf.size(); ++i)
    CHECK(buf[i] == false);

  bool *p = buf.data();
  for(size_t i = 0; i < buf.size(); ++i)
    p[i] = (i % 2 == 0);

  buf.resize(8);
  CHECK(buf.size() == 8);
  for(size_t i = 0; i < 5; ++i)
    CHECK(buf[i] == (i % 2 == 0));
  for(size_t i = 5; i < 8; ++i)
    CHECK(buf[i] == false);

  scratchBuffer<bool> other;
  CHECK(other.empty());
  other.swap(buf);
  CHECK(buf.empty());
  CHECK(other.size() == 8);
  CHECK(other[0] == true);
}

TEST_CASE("store<bool> pack and unpack") {
  const entitySet dom = test_domain();
  store<bool> src, dst;
  fill(src, dom);
  dst.allocate(dom);
  pack_round_trip(src.Rep(), dst.Rep(), dom);
  FORALL(dom, e) {
    CHECK(dst[e] == pattern(e, 0));
  } ENDFORALL;
}

TEST_CASE("store<bool> HDF5 write and read") {
  const entitySet dom = test_domain();
  const std::string filename = "test_bool_store.h5";
  store<bool> src;
  fill(src, owned_domain());

  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeContainerRAW(file_id, "flags", src.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  store<bool> dst;
  file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  readContainerRAW(file_id, "flags", dst.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  check_read_partition(dst.domain(), dom);
  FORALL(dst.domain() & dom, e) {
    CHECK(dst[e] == pattern(e, 0));
  } ENDFORALL;
  remove_file(filename);
}

TEST_CASE("storeVec<bool> pack and unpack") {
  const entitySet dom = test_domain();
  const int vs = 3;
  storeVec<bool> src, dst;
  fill(src, dom, vs);
  dst.allocate(dom);
  dst.setVecSize(vs);
  pack_round_trip(src.Rep(), dst.Rep(), dom);
  FORALL(dom, e) {
    for(int j = 0; j < vs; ++j)
      CHECK(dst[e][j] == pattern(e, j));
  } ENDFORALL;
}

TEST_CASE("storeVec<bool> HDF5 write and read") {
  const entitySet dom = test_domain();
  const int vs = 3;
  const std::string filename = "test_bool_storeVec.h5";
  storeVec<bool> src;
  fill(src, owned_domain(), vs);

  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeContainerRAW(file_id, "flags", src.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  storeVec<bool> dst;
  file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  readContainerRAW(file_id, "flags", dst.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  check_read_partition(dst.domain(), dom);
  CHECK(dst.vecSize() == vs);
  FORALL(dst.domain() & dom, e) {
    for(int j = 0; j < vs; ++j)
      CHECK(dst[e][j] == pattern(e, j));
  } ENDFORALL;
  remove_file(filename);
}

TEST_CASE("storeVec<bool> thaw to dstoreVec<bool>") {
  const entitySet dom = test_domain();
  const int vs = 3;
  storeVec<bool> src;
  fill(src, dom, vs);

  storeRepP thawedRep = src.Rep()->thaw();
  dstoreVec<bool> thawed(thawedRep);
  REQUIRE(thawed.domain() == dom);
  REQUIRE(thawed.getVecSize() == vs);
  FORALL(dom, e) {
    for(int j = 0; j < vs; ++j)
      CHECK(thawed[e][j] == pattern(e, j));
  } ENDFORALL;

  dstoreVec<bool> unpacked;
  unpacked.setVecSize(vs);
  unpacked.allocate(dom);
  pack_round_trip(thawed.Rep(), unpacked.Rep(), dom);
  FORALL(dom, e) {
    for(int j = 0; j < vs; ++j)
      CHECK(unpacked[e][j] == pattern(e, j));
  } ENDFORALL;

  std::stringstream ss;
  thawed.Rep()->Print(ss);
  dstoreVec<bool> parsed;
  parsed.Rep()->Input(ss);
  REQUIRE(parsed.domain() == dom);
  FORALL(dom, e) {
    for(int j = 0; j < vs; ++j)
      CHECK(parsed[e][j] == pattern(e, j));
  } ENDFORALL;
}

TEST_CASE("multiStore<bool> pack and unpack") {
  const entitySet dom = test_domain();
  multiStore<bool> src, dst;
  fill(src, dom);
  allocate_multi(dst, dom);
  pack_round_trip(src.Rep(), dst.Rep(), dom);
  FORALL(dom, e) {
    REQUIRE(dst.vec_size(e) == multi_count(e));
    for(int j = 0; j < multi_count(e); ++j)
      CHECK(dst[e][j] == pattern(e, j));
  } ENDFORALL;
}

TEST_CASE("multiStore<bool> HDF5 write and read") {
  const entitySet dom = test_domain();
  const std::string filename = "test_bool_multiStore.h5";
  multiStore<bool> src;
  fill(src, owned_domain());

  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeContainerRAW(file_id, "flags", src.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  // readContainerRAW cannot restore multiStore element counts, so check the
  // flattened data written by the bool hdf5write path directly.
  if(MPI_rank == 0) {
    file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT,
                           MPI_COMM_SELF);
    hid_t group_id = H5Gopen(file_id, "flags", H5P_DEFAULT);
    scratchBuffer<bool> values;
    readVectorSerial(group_id, "data", values);
    H5Gclose(group_id);
    hdf5CloseFile(file_id, MPI_COMM_SELF);

    size_t i = 0;
    FORALL(dom, e) {
      for(int j = 0; j < multi_count(e); ++j, ++i) {
        if(i < values.size())
          CHECK(values[i] == pattern(e, j));
      }
    } ENDFORALL;
    CHECK(i == values.size());
  }
  remove_file(filename);
}

TEST_CASE("multiStore<bool> thaw to dmultiStore<bool>") {
  const entitySet dom = test_domain();
  multiStore<bool> src;
  fill(src, dom);

  storeRepP thawedRep = src.Rep()->thaw();
  dmultiStore<bool> thawed(thawedRep);
  REQUIRE(thawed.domain() == dom);
  FORALL(dom, e) {
    REQUIRE(int(thawed[e].size()) == multi_count(e));
    for(int j = 0; j < multi_count(e); ++j)
      CHECK(thawed[e][j] == pattern(e, j));
  } ENDFORALL;

  dmultiStore<bool> unpacked;
  unpacked.allocate(dom);
  pack_round_trip(thawed.Rep(), unpacked.Rep(), dom);
  FORALL(dom, e) {
    REQUIRE(int(unpacked[e].size()) == multi_count(e));
    for(int j = 0; j < multi_count(e); ++j)
      CHECK(unpacked[e][j] == pattern(e, j));
  } ENDFORALL;

  std::stringstream ss;
  thawed.Rep()->Print(ss);
  CHECK(!ss.str().empty());
}

TEST_CASE("store<std::vector<bool> > pack, unpack, and HDF5") {
  // The user defined converter for std::vector<bool> has a bool base type.
  const entitySet dom = test_domain();
  store<std::vector<bool> > src, dst;
  fill(src, dom);
  dst.allocate(dom);
  pack_round_trip(src.Rep(), dst.Rep(), dom);
  FORALL(dom, e) {
    CHECK(dst[e] == vector_value(e));
  } ENDFORALL;

  const std::string filename = "test_bool_vector_store.h5";
  store<std::vector<bool> > owned;
  fill(owned, owned_domain());
  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeContainerRAW(file_id, "flags", owned.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  store<std::vector<bool> > read;
  file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  readContainerRAW(file_id, "flags", read.Rep(), MPI_COMM_WORLD);
  hdf5CloseFile(file_id);

  check_read_partition(read.domain(), dom);
  FORALL(read.domain() & dom, e) {
    CHECK(read[e] == vector_value(e));
  } ENDFORALL;
  remove_file(filename);
}

TEST_CASE("writeUnorderedStore and readUnorderedVector with bool") {
  const entitySet dom = test_domain();
  const std::string filename = "test_bool_unordered.h5";
  store<bool> src;
  fill(src, owned_domain());
  const_store<bool> csrc(src.Rep());

  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeUnorderedStore(file_id, csrc, owned_domain(), "flags");
  hdf5CloseFile(file_id);

  if(MPI_rank == 0) {
    file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT,
                           MPI_COMM_SELF);
    scratchBuffer<bool> values;
    readVectorSerial(file_id, "flags", values);
    hdf5CloseFile(file_id, MPI_COMM_SELF);

    CHECK(values.size() == size_t(dom.size()));
    size_t i = 0;
    FORALL(dom, e) {
      if(i < values.size())
        CHECK(values[i] == pattern(e, 0));
      ++i;
    } ENDFORALL;
  }
  remove_file(filename);
}

TEST_CASE("writeMultiStore and readMultiStore with bool") {
  const entitySet dom = sliced_domain();
  const std::string filename = "test_bool_multiStoreIO.h5";
  fact_db facts;
  facts.put_distribute_info(make_test_distribution(dom));

  multiStore<bool> src;
  fill(src, dom);

  hid_t file_id = hdf5CreateFile(filename.c_str(), H5F_ACC_TRUNC,
                                 H5P_DEFAULT, H5P_DEFAULT);
  writeMultiStore(file_id, "flags", src, dom, facts);
  hdf5CloseFile(file_id);

  multiStore<bool> dst;
  file_id = hdf5OpenFile(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  readMultiStore(file_id, "flags", dst, dom, facts);
  hdf5CloseFile(file_id);

  CHECK(dst.domain() == dom);
  FORALL(dom, e) {
    CHECK(dst.vec_size(e) == multi_count(e));
    for(int j = 0; j < std::min(dst.vec_size(e), multi_count(e)); ++j)
      CHECK(dst[e][j] == pattern(e, j));
  } ENDFORALL;
  remove_file(filename);
}

TEST_CASE("MPI-IO store, storeVec, and multiStore with bool") {
  const entitySet dom = sliced_domain();
  fact_db facts;
  facts.put_distribute_info(make_test_distribution(dom));
  const int xfer = DXFER_INDEPENDENT_IO;

  SUBCASE("store<bool>") {
    std::string filename = "test_bool_store.mpiio";
    store<bool> src;
    fill(src, dom);
    const_store<bool> csrc(src.Rep());
    pmpi_writeStoreP(filename, csrc, dom, facts, xfer, false);

    store<bool> dst;
    pmpi_readStoreP(filename, dst, dom, facts, xfer);
    CHECK(dst.domain() == dom);
    FORALL(dom, e) {
      CHECK(dst[e] == pattern(e, 0));
    } ENDFORALL;
    remove_file(filename);
  }

  SUBCASE("storeVec<bool>") {
    std::string filename = "test_bool_storeVec.mpiio";
    const int vs = 3;
    storeVec<bool> src;
    fill(src, dom, vs);
    const_storeVec<bool> csrc(src.Rep());
    pmpi_writeStoreVecP(filename, csrc, dom, facts, xfer, false);

    storeVec<bool> dst;
    pmpi_readStoreVecP(filename, dst, dom, facts, xfer);
    CHECK(dst.domain() == dom);
    CHECK(dst.vecSize() == vs);
    FORALL(dom, e) {
      for(int j = 0; j < vs; ++j)
        CHECK(dst[e][j] == pattern(e, j));
    } ENDFORALL;
    remove_file(filename);
  }

  SUBCASE("multiStore<bool>") {
    std::string filename = "test_bool_multiStore.mpiio";
    multiStore<bool> src;
    fill(src, dom);
    pmpi_writeMultiStoreP(filename, src, dom, facts, xfer);

    multiStore<bool> dst;
    pmpi_readMultiStoreP(filename, dst, dom, facts, xfer);
    CHECK(dst.domain() == dom);
    FORALL(dom, e) {
      CHECK(dst.vec_size(e) == multi_count(e));
      for(int j = 0; j < std::min(dst.vec_size(e), multi_count(e)); ++j)
        CHECK(dst[e][j] == pattern(e, j));
    } ENDFORALL;
    remove_file(filename);
  }
}

int main(int argc, char **argv) {
  Loci::Init(&argc, &argv);

  doctest::Context context;
  context.applyCommandLine(argc, argv);
  // Every rank must run every test case so their collectives stay aligned.
  context.setOption("abort-after", 0);
  const int local_failure = context.run() == 0 ? 0 : 1;
  int failure = 0;
  MPI_Allreduce(&local_failure, &failure, 1, MPI_INT, MPI_MAX,
                MPI_COMM_WORLD);

  std::cout.flush();
  std::cerr.flush();
  MPI_Barrier(MPI_COMM_WORLD);
  if(failure == 0 && MPI_rank == 0)
    std::cout << "SUCCESS!" << std::endl;

  Loci::Finalize();
  return failure;
}

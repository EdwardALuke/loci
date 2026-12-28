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
#ifndef LOCI_GPUMAP_H_
#define LOCI_GPUMAP_H_

#include <Config/conf.h>


#include <Tools/debug.h>
#include <Map_rep.h>
#include <gpurep.h>
namespace Loci {

  constexpr int CUDA_REDUCE_MAP_BLOCK_SIZE = 64 ;
  template<int BLOCK_SIZE> struct CUDAReduceMapInfo_t {
    vector<int> starts ;
    vector<int> sizes ;
    vector<int> offsets ;
    vector<Loci::Array<int,BLOCK_SIZE> > mapimage ;
  } ;

  typedef struct CUDAReduceMapInfo_t<CUDA_REDUCE_MAP_BLOCK_SIZE> CUDAReduceMapInfo ;

  template<int BLOCK_SIZE>
  void CUDAReduceMap(const_Map &minput,entitySet dom,
                     CUDAReduceMapInfo_t<BLOCK_SIZE> &blockmap)  {
    // Grab map data and sort it based on access entities
    vector<pair<int,int> > maplist(dom.size()) ;
    int cnt = 0 ;
    FORALL(dom,_e_) {
      maplist[cnt].first = minput[_e_] ;
      maplist[cnt].second = _e_ ;
      cnt++ ;
    } ENDFORALL ;
    sort(maplist.begin(),maplist.end()) ;
    // get the sizes of the serial threads
    vector<int> counts ;
    cnt = 0 ;
    int last = maplist[0].first ;
    for(size_t i=0;i<maplist.size();++i) {
      if(last != maplist[i].first) {
        counts.push_back(cnt) ;
        cnt = 0 ;
        last = maplist[i].first ;
      }
      cnt++ ;
    }
    counts.push_back(cnt) ;
    // Compute offsets so we can loop over clusters
    vector<int> offsets(counts.size()+1,0) ;
    for(size_t i=0;i<counts.size();++i) {
      offsets[i+1] = offsets[i] + counts[i] ;
#ifdef VERBOSE
      Loci::debugout << "counts[i]=" << counts[i] ;
      for(int j=0;j<counts[i];++j) {
        Loci::debugout << " (" << maplist[offsets[i]+j].first
                       << ' ' << maplist[offsets[i]+j].second
                       << ")" ;
      }
      Loci::debugout << std::endl ;
#endif
    }

    // Now divide work into BLOCK_SIZE thread block segments based on
    // contiguous target numbering.
#ifdef VERBOSE
    Loci::debugout << "counts.size()=" << counts.size() << std::endl ;
#endif
    vector<int> block_starts;
    for(size_t i=0;i<counts.size();) {
      block_starts.push_back(i) ;
      int block_next = maplist[offsets[i]].first+BLOCK_SIZE ;
      if(i+BLOCK_SIZE < counts.size() &&maplist[offsets[i+BLOCK_SIZE]].first == block_next) {
        i += BLOCK_SIZE ;
      } else {
        size_t next = i ;
        for(size_t j=i+1;j < min(counts.size(),i+BLOCK_SIZE);++j) {
          if(maplist[offsets[j]].first >= block_next) {
            next = j ;
            break ;
          }
        }
        if(next == i)
          i+= BLOCK_SIZE ;
        else
          i = next ;
      }
    }
#ifdef VERBOSE
    Loci::debugout << "numblocks = " << block_starts.size() << std::endl ;
#endif

    block_starts.push_back(counts.size()) ;
    vector<int> block_maxsz(block_starts.size()-1) ;
    int totsize = 0 ;
    for(size_t i=0;i<block_starts.size()-1;++i) {
      int mxsize = 0 ;
      int mnsize = counts[i] ;
      for(int j=block_starts[i];j<block_starts[i+1];++j) {
        mxsize = max(mxsize,counts[j]) ;
        mnsize = min(mnsize,counts[j]) ;
      }
      block_maxsz[i] = mxsize ;
      totsize += mxsize ;
    }
    vector<int> block_offsets(block_maxsz.size()+1) ;
    block_offsets[0] = 0 ;
    for(size_t i=0;i<block_starts.size()-1;++i) {
      block_offsets[i+1] = block_offsets[i]+block_maxsz[i] ;
    }
    vector<int> block_base(block_starts.size()) ;
    for(size_t i=0;i<block_starts.size()-1;++i)
      block_base[i] = maplist[offsets[block_starts[i]]].first ;
    block_base.back() = maplist.back().first+1 ;
    // This is the inverse map stored in a blocked form
    vector<Loci::Array<int,BLOCK_SIZE> > blockedmap(totsize) ;
    // Now fill in map
    for(size_t i=0;i<block_starts.size()-1;++i) {
      int block_target_base = block_base[i] ;
      // First fill in the map with negative one sentinels
      for(int j=0;j<block_maxsz[i];++j)
        for(int k=0;k<BLOCK_SIZE;++k)
          blockedmap[block_offsets[i]+j][k] = -1 ;
      //Now loop over blocked map inserting data into the blockedmap
#ifdef VERBOSE
      Loci::debugout << "#"<< i << ",end" << block_base[i+1] << "m" << maplist[offsets[block_starts[i]]].first << std::endl ;
#endif
      for(int j=block_starts[i];size_t(j+1) < offsets.size() && maplist[offsets[j]].first < block_base[i+1];
          j++) {
        FATAL(j >= block_starts[i]+BLOCK_SIZE) ;
        int thread = maplist[offsets[j]].first-block_target_base ;
        FATAL(thread >= BLOCK_SIZE || thread < 0) ;
        for(int k=0;k<counts[j];++k) {
#ifdef VERBOSE
          Loci::debugout << "#" << i << "k=" << k << ",tid" << thread
                         << "val="<< maplist[offsets[j]+k].second << std::endl ;
#endif
          blockedmap[block_offsets[i]+k][thread] = maplist[offsets[j]+k].second ;
        }
      }
    }

#ifdef VERBOSE
    for(size_t i=0;i<block_starts.size()-1;++i) {
      Loci::debugout << "block #" << i << " block base = " << block_base[i]
                     << "max size=" << block_maxsz[i] << std::endl ;
      for(int k=0;k<block_maxsz[i];++k) {
        for(int j=0;j<BLOCK_SIZE;++j) {
          if(blockedmap[block_offsets[i]+k][j] != -1)
            Loci::debugout << 'X' ;
          else
            Loci::debugout << '-' ;
        }
        Loci::debugout << std::endl ;
      }
    }
#endif
    blockmap.starts.swap(block_base) ;
    blockmap.sizes.swap(block_maxsz) ;
    blockmap.offsets.swap(block_offsets) ;
    blockmap.mapimage.swap(blockedmap) ;
    
  }

  template<class T> void copyVectorToGPU(T **gpuptr, vector<T> &cpudat) {
#ifdef USE_CUDA_RT
    cudaError_t err = cudaMalloc((void **) gpuptr,
                                 sizeof(T)*cpudat.size()) ;
    if(err != cudaSuccess) {
      cerr << "cudaMalloc  failed" << endl ;
      cerr << "error = " << cudaGetErrorString(err) << endl;
      Loci::Abort() ;
    }
    err = cudaMemcpy((void *)*gpuptr,cpudat.data(),
                     sizeof(T)*cpudat.size(),
                     cudaMemcpyHostToDevice) ;
    if(err != cudaSuccess) {
      cerr << "cudaMemcpy  failed" << endl ;
      cerr << "error = " << cudaGetErrorString(err) << endl;
      Loci::Abort() ;
    }
#endif
  }

  template<int BLOCK_SIZE> struct ApplyMapLoopInfo_t {
    // Per block data
    int *base ; // Base for each block
    int *sizes ;// number of iterations within each block
    int *image_offsets ; // block offsets into blocked image map
    Loci::Array<int,BLOCK_SIZE> *image ;
    int numblocks ;
    ApplyMapLoopInfo_t(): base(nullptr),sizes(nullptr),image_offsets(nullptr),
                          image(nullptr),numblocks(0) {}
    GPU_DECL int block_base(int b) const { return base[b] ; }
    GPU_DECL int get_size(int b) const { return sizes[b] ; }
    // Get image for block b, thread t, iteration k
    GPU_DECL int get_range(int b, int t) const { return base[b]+t; }
    GPU_DECL int get_image(int b,int t,int k) const
    {return image[image_offsets[b]+k][t] ;}
    GPU_DECL int get_numblocks() const { return numblocks ; }
    GPU_DECL int get_blocksize() const { return BLOCK_SIZE ; }
    bool is_initialized() const { return base != nullptr ; }
    void initialize(Loci::storeRepP mp, entitySet dom) {
      const_Map mapping;
      mapping.setRep(mp) ;
      Loci::CUDAReduceMapInfo mapping_dat ;
      Loci::CUDAReduceMap(mapping,dom,mapping_dat) ;
      copyVectorToGPU(&base, mapping_dat.starts) ;
      copyVectorToGPU(&sizes, mapping_dat.sizes) ;
      copyVectorToGPU(&image_offsets,mapping_dat.offsets) ;
      copyVectorToGPU(&image,mapping_dat.mapimage) ;
      numblocks = mapping_dat.sizes.size() ;
    }
    template <class T> GPU_DECL void kernel_driver(T &cop) {
#ifdef __CUDACC__
      const int b = blockIdx.x ;
      const int t = threadIdx.x ;
      const int mapval = get_range(b,t) ;
      for(int k=0;k<get_size(b);++k) {
        int _e_ = get_image(b,t,k) ;
        if(_e_ >=0)
          cop(_e_,mapval) ;
      }
#else
      fatal(true) ;
#endif
    }
  } ;
  
  typedef struct ApplyMapLoopInfo_t<CUDA_REDUCE_MAP_BLOCK_SIZE> ApplyMapLoopInfo ;
  
  class gpuMapRep : public MapRep {
  protected:
    MapRepP defermap ;
  public:
    gpuMapRep() {defermap = 0 ;}
    ~gpuMapRep() {}
    void setDeferMap(MapRepP dm) { defermap = dm ; }
    MapRepP getDeferMap() const { return defermap; }
    virtual void copyFrom(const storeRepP &fromMap, entitySet set) = 0 ;
  } ;

  class gpuMapRepI : public gpuMapRep {
    entitySet store_domain ;
    Entity *base_ptr ;
  public:
    gpuMapRepI() { base_ptr = 0 ; }
    gpuMapRepI(const entitySet &p) { allocate(p) ; }
    virtual void allocate(const entitySet &ptn) ;
    virtual ~gpuMapRepI() ;
    virtual storeRep *new_store(const entitySet &p) const ;
    virtual storeRep *new_store(const entitySet &p, const int* cnt) const ;
    virtual storeRepP remap(const dMap &m) const ;
    virtual storeRepP MapRemap(const dMap &dm, const dMap &rm) const ;
    virtual storeRepP freeze() ;
    virtual storeRepP thaw() ;
    virtual void compose(const dMap &m, const entitySet &context) ;
    virtual void copy(storeRepP &st, const entitySet &context) ;
    virtual void gather(const dMap &m, storeRepP &st,
                        const entitySet &context) ;
    virtual void scatter(const dMap &m, storeRepP &st,
                         const entitySet &context) ;
    
    virtual int pack_size(const entitySet& e, entitySet& packed) ;
    virtual int pack_size(const entitySet &e) ;
    virtual int estimated_pack_size(const entitySet &e) ;
    virtual void pack(void *ptr, int &loc, int &size, const entitySet &e) ;
    virtual void unpack(void *ptr, int &loc, int &size, const sequence &seq) ;
    virtual void pack(void *ptr, int &loc,
                      int &size, const entitySet &e, const Map& remap) ;
    virtual void unpack(void *ptr, int &loc,
                        int &size, const sequence &seq, const dMap& remap) ;
    
    virtual entitySet domain() const ;

    virtual entitySet image(const entitySet &domain) const ;
    virtual std::pair<entitySet,entitySet>
      preimage(const entitySet &codomain) const ;
    virtual storeRepP get_map() ;
    virtual std::ostream &Print(std::ostream &s) const ;
    virtual std::istream &Input(std::istream &s) ;
    virtual void readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en) ;
    virtual void writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name,  entitySet& en) const ;
#ifdef H5_HAVE_PARALLEL
    virtual void readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en, hid_t xfer_plist_id) ;
    virtual void writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name,  entitySet& en, hid_t xfer_plist_id) const ;
#endif    

    Entity * get_base_ptr() const { Entity * p = 0 ; if(alloc_id>=0) p = ((Entity *)GPUstoreAllocateData[alloc_id].base_ptr) -GPUstoreAllocateData[alloc_id].base_offset ; return p ; }
    virtual storeRepP expand(entitySet &out_of_dom, std::vector<entitySet> &init_ptn) ;
    virtual DatatypeP getType() ;
    virtual frame_info get_frame_info() ;
    virtual void copyFrom(const storeRepP &fromMap, entitySet set)  ;
    virtual store_type RepType() const ;
  } ;
  
  typedef NPTR<gpuMapRep> gpuMapRepP ;

  class gpuMap : public store_instance {
    friend class const_gpuMap ;
    typedef gpuMapRepI MapType ;
    Entity* base_ptr ;
    gpuMap(const gpuMap &var) { setRep(var.Rep()) ; }
    gpuMap & operator=(const gpuMap &str) { setRep(str.Rep()) ; return *this ;}
  public:
    gpuMap() { setRep(new MapType) ;}
    gpuMap(storeRepP rp) { setRep(rp) ; }

    virtual ~gpuMap() ;

    virtual void notification() ;

    gpuMap & operator=(storeRepP p) { setRep(p) ; return *this ;}
    
    void allocate(const entitySet &ptn) { Rep()->allocate(ptn) ; }

    entitySet domain() const { return Rep()->domain() ; }

    operator MapRepP() {
      MapRepP p(Rep()) ;
      fatal(p==0) ;
      return p ; }
    Entity &elem(Entity indx) { 
#ifdef BOUNDS_CHECK
      fatal(base_ptr==NULL);
      fatal(!((Rep()->domain()).inSet(indx))) ;
#endif
      return base_ptr[indx]; }
    const Entity &const_elem(Entity indx)  const { 
#ifdef BOUNDS_CHECK
      fatal(base_ptr==NULL);
      fatal(!((Rep()->domain()).inSet(indx))) ;
#endif
      return base_ptr[indx]; }
    Entity &operator[](Entity indx) { return elem(indx); }
    const Entity &operator[](Entity indx) const { return const_elem(indx) ; }
    Entity &operator[](size_t indx) { return elem(indx); }
    const Entity &operator[](size_t indx) const { return const_elem(indx) ; }
    //        operator int*() { return base_ptr; }
    std::ostream &Print(std::ostream &s) const { return Rep()->Print(s) ; }
    std::istream &Input(std::istream &s) { return Rep()->Input(s) ; }

    entitySet image(const entitySet &dom) const {
      return MapRepP(Rep())->image(dom) ;
    }
    std::pair<entitySet,entitySet> preimage(const entitySet &codomain) const {
      return MapRepP(Rep())->preimage(codomain) ;
    }
    int getRangeKeySpace() const { return MapRepP(Rep())->getRangeKeySpace() ; }
    void setRangeKeySpace(int v) { MapRepP(Rep())->setRangeKeySpace(v) ; }
    Entity *ptr() { return base_ptr ; }
  } ;

  inline std::ostream & operator<<(std::ostream &s, const gpuMap &m)
    { return m.Print(s) ; }
  inline std::istream & operator>>(std::istream &s, gpuMap &m)
    { return m.Input(s) ; }

  class const_gpuMap : public store_instance {
    typedef gpuMapRepI MapType ;
    const Entity* base_ptr ;
    const_gpuMap(const const_Map &var) {setRep(var.Rep()) ; }
    const_gpuMap(const Map &var) {setRep(var.Rep()); }
    const_gpuMap & operator=(const Map &str) { setRep(str.Rep()) ; return *this ;}
    const_gpuMap & operator=(const const_Map &str)
    { setRep(str.Rep()) ; return *this ;}
  public:
    const_gpuMap()
    { setRep(new MapType); }
    const_gpuMap(storeRepP rp) { setRep(rp) ; }
    
    virtual ~const_gpuMap() ;
    virtual void notification() ;

    virtual instance_type access() const ;
        
    const_gpuMap & operator=(storeRepP p) { setRep(p) ; return *this ;}

    entitySet domain() const { return Rep()->domain(); }
    operator MapRepP()
    { MapRepP p(Rep()) ; fatal(p==0) ; return p ; }
    const Entity &const_elem(Entity indx)  const {
#ifdef BOUNDS_CHECK
      fatal(base_ptr==NULL);
      fatal(!((Rep()->domain()).inSet(indx))) ;
#endif
      return base_ptr[indx]; }
    const Entity &operator[](Entity indx) const { return const_elem(indx) ; }
    const Entity &operator[](size_t indx) const { return const_elem(indx) ; }
    std::ostream &Print(std::ostream &s) const { return Rep()->Print(s) ; }
    int getRangeKeySpace() const { return MapRepP(Rep())->getRangeKeySpace() ; }
    const Entity *ptr() const { return base_ptr ; }
  } ;

  inline std::ostream & operator<<(std::ostream &s, const const_gpuMap &m)
  { return m.Print(s) ; }

}


#endif

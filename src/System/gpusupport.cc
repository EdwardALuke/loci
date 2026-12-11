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
#include "loci_globs.h"
#include "sched_tools.h"
#include "dist_tools.h"
#include "param_rule.h"
#include "thread.h"
#include <Tools/except.h>
#include <constraint.h>
#include <new>
#include "comp_tools.h"
#include <gpurep.h>
#include "gpuMap.h"
#include "gpumultiMap.h"
#include <multiMap.h>

using std::bad_alloc ;
using std::map ;
using std::vector ;
using std::set ;
using std::list ;

using std::pair ;
using std::make_pair ;

using std::ostringstream ;
using std::string ;
using std::endl ;
using std::cout ;
using std::ios ;
using std::ofstream ;
using std::istream ;
using std::ostream ;

///////////////////////////////////
#include <sstream>
#include <algorithm>
#include <sys/time.h> // for gettimeofday function
///////////////////////////////////

namespace Loci {
  std::vector<GPUstoreAllocateInfo> GPUstoreAllocateData ;
  std::vector<int> GPUstoreAllocateFreeList ;

  int getGPUStoreAllocateID() {
    // allocate slot in storeAllocateData
    int id = GPUstoreAllocateData.size() ;
    if(!GPUstoreAllocateFreeList.empty()) {
      id = GPUstoreAllocateFreeList.back() ;
      GPUstoreAllocateFreeList.pop_back() ;
    } else {
      GPUstoreAllocateData.push_back(GPUstoreAllocateInfo()) ;
    }
    GPUstoreAllocateData[id].alloc_ptr1 = 0 ;
    GPUstoreAllocateData[id].alloc_ptr2 = 0 ;
    GPUstoreAllocateData[id].base_ptr = 0 ;
    GPUstoreAllocateData[id].base_offset = 0 ;
    GPUstoreAllocateData[id].size = 0 ;
    GPUstoreAllocateData[id].allocated_size = 0 ;
    GPUstoreAllocateData[id].allocated = true ;
    GPUstoreAllocateData[id].allocset = EMPTY ;
    return id ;
  }
    
  void releaseGPUStoreAllocateID(int id) {
    GPUstoreAllocateData[id].alloc_ptr1 = 0 ;
    GPUstoreAllocateData[id].alloc_ptr2 = 0 ;
    GPUstoreAllocateData[id].base_ptr = 0 ;
    GPUstoreAllocateData[id].base_offset = 0 ;
    GPUstoreAllocateData[id].size = 0 ;
    GPUstoreAllocateData[id].allocated_size = 0 ;
    GPUstoreAllocateData[id].allocated = false ;
    GPUstoreAllocateData[id].allocset = EMPTY ;
    GPUstoreAllocateFreeList.push_back(id) ;
  }

  using std::pair ;
  using std::make_pair ;
  
  void gpuMapRepI::allocate(const entitySet &ptn) {
    if(alloc_id < 0)
      alloc_id = getGPUStoreAllocateID() ;

    GPUstoreAllocateData[alloc_id].template allocBasic<Entity>(ptn,1) ;
    store_domain = GPUstoreAllocateData[alloc_id].allocset ;
    base_ptr = (((Entity *) GPUstoreAllocateData[alloc_id].base_ptr) -
		GPUstoreAllocateData[alloc_id].base_offset) ;
      
    dispatch_notify() ;
    return ;
  }

  gpuMapRepI::~gpuMapRepI() {
    if(alloc_id>=0) {
      GPUstoreAllocateData[alloc_id].template release<Entity>() ;
      releaseGPUStoreAllocateID(alloc_id) ;
      alloc_id = -1 ;
    }
  }

  storeRep *gpuMapRepI::new_store(const entitySet &p) const {
    return new gpuMapRepI(p)  ;
  }
  storeRep *gpuMapRepI::new_store(const entitySet &p, const int* count) const {
    storeRep* sp = 0 ;
    cerr << " This method should not be called for a Map " << endl ;
    return sp ;
  }
  storeRepP gpuMapRepI::MapRemap(const dMap &dm, const dMap &rm) const {
    cerr << "remap should not be called for gpuMap" << endl ;
    debugger_() ;
    entitySet newdomain = dm.domain() & domain() ;
    pair<entitySet,entitySet> mappimage = preimage(rm.domain()) ;
    newdomain &= mappimage.first ;
    entitySet mapimage = dm.image(newdomain) ;
    Map s ;
    s.Rep()->setDomainKeySpace(getDomainKeySpace()) ;
    MapRepP(s.Rep())->setRangeKeySpace(getRangeKeySpace()) ;
    s.allocate(mapimage) ;
    storeRepP my_store = getRep() ;
    s.Rep()->scatter(dm,my_store,newdomain) ;
    MapRepP(s.Rep())->compose(rm,mapimage) ;
    return s.Rep() ;
  }

  storeRepP gpuMapRepI::remap(const dMap &m) const {
    cerr << "Map shouldn't use remap!" << endl ;
    return MapRemap(m,m) ;
  }

  void gpuMapRepI::compose(const dMap &m, const entitySet &context) {
    cerr << "compose should not be called for gpuMap" << endl ;
    debugger_() ;


    fatal((context-store_domain) != EMPTY) ;
    fatal((image(context)-m.domain()) != EMPTY) ;
    FORALL(context,i) {
      base_ptr[i] = m[base_ptr[i]] ;
    } ENDFORALL ;
  }

  void gpuMapRepI::copy(storeRepP &st, const entitySet &context) {
    cerr << "copy should not be called for gpuMap" << endl ;
    debugger_() ;
    const_Map s(st) ;
    fatal((context-domain()) != EMPTY) ;
    fatal((context-s.domain()) != EMPTY) ;
    FORALL(context,i) {
      base_ptr[i] = s[i] ;
    } ENDFORALL ;
  }

  void gpuMapRepI::gather(const dMap &m, storeRepP &st, const entitySet &context) {
    cerr << "gather should not be called for gpuMap" << endl ;
    debugger_() ;
    const_Map s(st) ;
    fatal(base_ptr == 0 && context != EMPTY) ;
    fatal((m.image(context) - s.domain()) != EMPTY) ; 
    fatal((context - domain()) != EMPTY) ;
    FORALL(context,i) {
      base_ptr[i] = s[m[i]] ;
    } ENDFORALL ;
  }

  void gpuMapRepI::scatter(const dMap &m,storeRepP &st, const entitySet &context) {
    cerr << "scatter should not be called for gpuMap" << endl ;
    debugger_() ;
    const_Map s(st) ;
    fatal(base_ptr == 0 && context != EMPTY) ;
    fatal((context - s.domain()) != EMPTY) ;
    fatal((m.image(context) - domain()) != EMPTY) ;
    fatal((context - m.domain()) != EMPTY);

    FORALL(context,i) {
      base_ptr[m[i]] = s[i] ;
    } ENDFORALL ;
  }
 
  int gpuMapRepI::pack_size(const entitySet &e) {
    fatal((e - domain()) != EMPTY);
    int size ;
    size = sizeof(Entity) * e.size() ;
    return(size) ;
  }
  int gpuMapRepI::estimated_pack_size(const entitySet &e) {
   
    return e.size()*sizeof(Entity) ;
  }
  int gpuMapRepI::
  pack_size(const entitySet& e, entitySet& packed) {
    packed = domain() & e ;
    int size = sizeof(Entity) * packed.size() ;
    return size ;
  }
  
  void gpuMapRepI::pack(void *outbuf, int &position, int &outcount, const entitySet &eset) 
  {
    cerr << "pack should not be called for gpuMap" << endl ;
    debugger_() ;
    for( size_t i = 0; i < eset.num_intervals(); i++) {
      const Loci::int_type begin = eset[i].first ;
      int t = eset[i].second - eset[i].first + 1 ;
      MPI_Pack( &base_ptr[begin], t, MPI_INT, outbuf, outcount, 
                &position, MPI_COMM_WORLD) ;
    }
  }
  
  void gpuMapRepI::pack(void *outbuf, int &position,
                     int &outcount, const entitySet &eset, const Map& remap) 
  {
    cerr << "pack should not be called for gpuMap" << endl ;
    debugger_() ;
    for( size_t i = 0; i < eset.num_intervals(); i++) {
      const Loci::int_type begin = eset[i].first ;
      int t = eset[i].second - eset[i].first + 1 ;
      std::vector<int> img(t) ;
      for(int k=0;k<t;++k)
        img[k] = remap[base_ptr[begin+k]] ;
      MPI_Pack(img.data(), t, MPI_INT, outbuf, outcount, &position, MPI_COMM_WORLD) ;
    }
  }
  
  void gpuMapRepI::unpack(void *inbuf, int &position, int &insize, const sequence &seq) {

    cerr << "unpack should not be called for gpuMap" << endl ;
    debugger_() ;
    for(size_t i = 0; i < seq.num_intervals(); ++i) {
      if(seq[i].first > seq[i].second) {
        const Loci::int_type stop = seq[i].second ;
        for(Loci::int_type indx = seq[i].first; indx != stop-1; --indx)
          MPI_Unpack( inbuf, insize, &position, &base_ptr[indx],
                      1 , MPI_INT, MPI_COMM_WORLD) ;
      } else {
        Loci::int_type indx = seq[i].first ;
        int t = seq[i].second - seq[i].first + 1 ;
        MPI_Unpack( inbuf, insize, &position, &base_ptr[indx],
                    t, MPI_INT, MPI_COMM_WORLD) ;
      }
    }
  }

  void gpuMapRepI::unpack(void *inbuf, int &position,
                       int &insize, const sequence &seq, const dMap& remap) {

    cerr << "pack should not be called for gpuMap" << endl ;
    debugger_() ;
    for(size_t i = 0; i < seq.num_intervals(); ++i) {
      if(seq[i].first > seq[i].second) {
        const Loci::int_type stop = seq[i].second ;
        for(Loci::int_type indx = seq[i].first; indx != stop-1; --indx)
          MPI_Unpack( inbuf, insize, &position, &base_ptr[indx],
                      1 , MPI_INT, MPI_COMM_WORLD) ;
        // remap
        for(Loci::int_type indx=seq[i].first;indx!=stop-1;--indx)
          base_ptr[indx] = remap[base_ptr[indx]] ;
      } else {
        Loci::int_type indx = seq[i].first ;
        int t = seq[i].second - seq[i].first + 1 ;
        MPI_Unpack( inbuf, insize, &position, &base_ptr[indx],
                    t, MPI_INT, MPI_COMM_WORLD) ;
        // remap
        for(int k=0;k<t;++k)
          base_ptr[indx+k] = remap[base_ptr[indx+k]] ;
      }
    }
  }

  entitySet gpuMapRepI::domain() const {
    //    return defermap->domain() ;
    return store_domain ;
  }

  entitySet gpuMapRepI::image(const entitySet &domain) const {
    return defermap->image(domain) ;
  }

  pair<entitySet,entitySet>
  gpuMapRepI::preimage(const entitySet &codomain) const  {
    return defermap->preimage(codomain) ;
  }
  
  storeRepP gpuMapRepI::expand(entitySet &out_of_dom, std::vector<entitySet> &ptn) {
    cerr << "expand should not be called for gpuMap" << endl ;
    debugger_() ;
    return getRep() ;
  }

  storeRepP gpuMapRepI::freeze() {
    cerr << "freeze should not be called for gpuMap" << endl ;
    debugger_() ;
    return getRep() ;
  }
  
  storeRepP gpuMapRepI::thaw() {
    cerr << "thaw should not be called for gpuMap" << endl ;
    debugger_() ;
    return getRep() ;
  }
  storeRepP gpuMapRepI::get_map() {
    cerr << "get_map should not be called for gpuMap" << endl ;
    debugger_() ;
    store<int> sizes ;
    sizes.allocate(store_domain) ;
    FORALL(store_domain,i) {
      sizes[i] = 1 ;
    } ENDFORALL ;
    multiMap result ;
    result.Rep()->setDomainKeySpace(getDomainKeySpace()) ;
    MapRepP(result.Rep())->setRangeKeySpace(getRangeKeySpace()) ;
    result.allocate(sizes) ;
    FORALL(store_domain,i) {
      result.begin(i)[0] = base_ptr[i] ;
    } ENDFORALL ;
    return result.Rep() ;
  }
    
  std::ostream &gpuMapRepI::Print(std::ostream &s) const {
    cerr << "Print should not be called for gpuMap" << endl ;
    debugger_() ;
    s << '{' << domain() << std::endl ;
    FORALL(domain(),ii) {
      s << base_ptr[ii] << std::endl ;
    }ENDFORALL ;
    s << '}' << std::endl ;
    return s ;
  }


  std::istream &gpuMapRepI::Input(std::istream &s) {
    cerr << "Input should not be called for gpuMap" << endl ;
    debugger_() ;
    entitySet e ;
    char ch ;
    
    do ch = s.get(); while(ch==' ' || ch=='\n') ;
    if(ch != '{') {
      std::cerr << "Incorrect Format while reading store" << std::endl ;
      s.putback(ch) ;
      return s ;
    }
    s >> e ;
    allocate(e) ;

    FORALL(e,ii) {
      s >> base_ptr[ii] ;
    } ENDFORALL ;
    
    do ch = s.get(); while(ch==' ' || ch=='\n') ;
    if(ch != '}') {
      std::cerr << "Incorrect Format while reading store" << std::endl ;
      s.putback(ch) ;
    }
    return s ;
  }
  DatatypeP gpuMapRepI::getType() {
    return DatatypeP(new AtomicType(INT)) ;
  }

  frame_info gpuMapRepI::get_frame_info() {
    cerr << "get_frame_info should not be called for gpuMap" << endl ;
    debugger_() ;
    warn(true) ;
    frame_info fi ;
    return fi ;
   }

  void gpuMapRepI::copyFrom(const storeRepP &p, entitySet set) {
#ifdef USE_CUDA_RT
    int setivals = set.num_intervals() ;
    Map m ;
    m.setRep(p) ;
    Entity *gpu_base_ptr = get_base_ptr() ;
    for(int i=0;i<setivals;++i) {
      int start = set[i].first ;
      int end = set[i].second ;
      int sz = end-start+1 ;

      cudaError_t err = cudaMemcpy(gpu_base_ptr+start,&m[start],
                                   sizeof(Entity)*sz,
			       cudaMemcpyHostToDevice) ;
      if(err!= cudaSuccess) {
	cerr << "cudaMemcpy failed in gpuMapRepI::copyFrom" << endl ;
	Loci::Abort() ;
      }

    }
#endif
  }

  store_type gpuMapRepI::RepType() const  {
    return GPUMAP ;
  }
  
  void gpuMapRepI::readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &usr_eset){
    warn(true) ; 
  } 

#ifdef H5_HAVE_PARALLEL 
  void gpuMapRepI::readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &usr_eset, hid_t xfer_plist_id){
    warn(true) ; 
  } 
#endif
  void gpuMapRepI::writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &usr_eset) const{
    warn(true) ;
  } 

#ifdef H5_HAVE_PARALLEL 
  void gpuMapRepI::writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &usr_eset, hid_t xfer_plist_id) const{
    warn(true) ;
  } 
#endif  
  gpuMap::~gpuMap() {}

  void gpuMap::notification() {
    NPTR<MapType> p(Rep()) ;
    if(p!=0)
      base_ptr = p->get_base_ptr() ;
    warn(p==0) ;
  }    

  const_gpuMap::~const_gpuMap() {}

  void const_gpuMap::notification() {
    NPTR<MapType> p(Rep()) ;
    if(p!=0)
      base_ptr = p->get_base_ptr() ;
    warn(p==0) ;
  }

  store_instance::instance_type const_gpuMap::access() const
  { return READ_ONLY ; }

  void gpumultiMapRepI::allocate(const entitySet &ptn) {
    store<int> count ;
    count.allocate(ptn) ;
    FORALL(ptn,i) {
      count[i] = 0 ;
    } ENDFORALL ;
    allocate(count) ;
  }

  void gpumultiMapRepI::allocate(const store<int> &sizes) {
    if(alloc_id < 0)
      alloc_id = getGPUStoreAllocateID() ;

    entitySet ptn = sizes.domain() ;
    int cntid = sizes.Rep()->get_alloc_id() ;
    GPUstoreAllocateData[alloc_id].template release<Entity>() ;
    GPUstoreAllocateData[alloc_id].template
      allocMulti<Entity>(storeAllocateData[cntid],ptn) ;

    base_ptr = ((Entity **)GPUstoreAllocateData[alloc_id].alloc_ptr2 -
		GPUstoreAllocateData[alloc_id].base_offset) ;
   
    store_domain = ptn ;
    dispatch_notify() ;
  }

  gpumultiMapRepI::~gpumultiMapRepI() {
    if(alloc_id>=0) {
      GPUstoreAllocateData[alloc_id].template release<Entity>() ;
      releaseGPUStoreAllocateID(alloc_id) ;
      alloc_id = -1 ;
    }
  }

  storeRep *gpumultiMapRepI::new_store(const entitySet &p) const {
    return new gpumultiMapRepI()  ;
  }
  storeRep *gpumultiMapRepI::new_store(const entitySet &p, const int* cnt) const {
    store<int> count ;
    count.allocate(p) ;
    int t= 0 ;
    FORALL(p, pi) {
      count[pi] = cnt[t++] ; 
    } ENDFORALL ;
    return new gpumultiMapRepI(count)  ;
  }
  storeRepP gpumultiMapRepI::MapRemap(const dMap &dm, const dMap &rm) const {
    cerr << "remap should not be called for gpumultiMap" << endl ;
    debugger_() ;
    entitySet newdomain = dm.domain() & domain() ;
    entitySet mapimage = dm.image(newdomain) ;
    multiMap s ;
    s.Rep()->setDomainKeySpace(getDomainKeySpace()) ;
    MapRepP(s.Rep())->setRangeKeySpace(getRangeKeySpace()) ;
    s.allocate(mapimage) ;
    storeRepP my_store = getRep() ;
    s.Rep()->scatter(dm,my_store,newdomain) ;
    MapRepP(s.Rep())->compose(rm,mapimage) ;
    return s.Rep() ;
  }
  storeRepP gpumultiMapRepI::remap(const dMap &m) const {
    cerr << "remap should not be used on gpumultiMap!" << endl ;
    return MapRemap(m,m) ;
  }

  void gpumultiMapRepI::compose(const dMap &m, const entitySet &context) {
    cerr << "compose should not be called for gpumultiMap" << endl ;
    debugger_() ;
    fatal((context-store_domain) != EMPTY) ;
    entitySet dom = m.domain() ;
    FORALL(context,i) {
      for(int *ii = base_ptr[i];ii!=base_ptr[i+1];++ii) {
        if(dom.inSet(*ii))
          *ii = m[*ii] ;
        else
          *ii = -1 ;
      }
    } ENDFORALL ;
  }

  void gpumultiMapRepI::copy(storeRepP &st, const entitySet &context) {
    cerr << "copy should not be called for gpumultiMap" << endl ;
    debugger_() ;
    const_multiMap s(st) ;
    fatal((context-domain()) != EMPTY) ;
    fatal((context-s.domain()) != EMPTY) ;

    store<int> count ;
    count.allocate(domain()) ;
    FORALL(domain()-context,i) {
      count[i] = base_ptr[i+1]-base_ptr[i] ;
    } ENDFORALL ;
    FORALL(context,i) {
      count[i] = s.end(i)-s.begin(i) ;
    } ENDFORALL ;

    int cntid = count.Rep()->get_alloc_id() ;
    GPUstoreAllocateInfo tmp ;
    tmp.template allocMulti<Entity>(storeAllocateData[cntid],count.domain()) ;

    Entity **new_base_ptr = ((Entity **)tmp.alloc_ptr2 -
			     tmp.base_offset) ;

    FORALL(domain()-context,i) {
      for(int j=0;j<count[i];++j) 
        new_base_ptr[i][j] = base_ptr[i][j] ;
    } ENDFORALL ;

    FORALL(context,i) {
      for(int j=0;j<count[i];++j)
        new_base_ptr[i][j] = s[i][j] ;
    } ENDFORALL ;
    GPUstoreAllocateData[alloc_id].template release<Entity>() ;
    GPUstoreAllocateData[alloc_id] = tmp ;
    base_ptr = new_base_ptr ;
    dispatch_notify() ;
  }

  void gpumultiMapRepI::gather(const dMap &m, storeRepP &st,
                            const entitySet  &context) {
    cerr << "gather should not be called for gpumultiMap" << endl ;
    debugger_() ;
    store<int> count ;
    const_multiMap s(st) ;
    count.allocate(domain()) ;
    FORALL(domain()-context,i) {
      count[i] = base_ptr[i+1]-base_ptr[i] ;
    } ENDFORALL ;
    FORALL(context,i) {
      count[i] = s.end(m[i])-s.begin(m[i]) ;
    } ENDFORALL ;

    int cntid = count.Rep()->get_alloc_id() ;
    GPUstoreAllocateInfo tmp ;
    tmp.template allocMulti<Entity>(storeAllocateData[cntid],count.domain()) ;

    Entity **new_base_ptr = ((Entity **)tmp.alloc_ptr2 -
			     tmp.base_offset) ;
    FORALL(domain()-context,i) {
      for(int j=0;j<count[i];++j) 
        new_base_ptr[i][j] = base_ptr[i][j] ;
    } ENDFORALL ;

    FORALL(context,i) {
      for(int j=0;j<count[i];++j)
        new_base_ptr[i][j] = s[m[i]][j] ;
    } ENDFORALL ;

    GPUstoreAllocateData[alloc_id].template release<Entity>() ;
    GPUstoreAllocateData[alloc_id] = tmp ;

    base_ptr = new_base_ptr ;
    dispatch_notify() ;
  }
 
  void gpumultiMapRepI::scatter(const dMap &m, storeRepP &st,
                             const entitySet  &context) {
    cerr << "scatter should not be called for gpumultiMap" << endl ;
    debugger_() ;
    store<int> count ;
    const_multiMap s(st) ;
    count.allocate(domain()) ;

    fatal((context != EMPTY) && (base_ptr == 0)) ;
    fatal((context - s.domain()) != EMPTY) ;
    fatal((context - m.domain()) != EMPTY);
    
    FORALL(domain()-m.image(context),i) {
      count[i] = base_ptr[i+1]-base_ptr[i] ;
    } ENDFORALL ;
    FORALL(context,i) {
      count[m[i]] = s.end(i)-s.begin(i) ;
    } ENDFORALL ;
    int cntid = count.Rep()->get_alloc_id() ;
    GPUstoreAllocateInfo tmp ;
    tmp.template allocMulti<Entity>(storeAllocateData[cntid],count.domain()) ;

    Entity **new_base_ptr = ((Entity **)tmp.alloc_ptr2 -
			     tmp.base_offset) ;

    FORALL(domain()-m.image(context),i) {
      for(int j=0;j<count[i];++j) 
        new_base_ptr[i][j] = base_ptr[i][j] ;
    } ENDFORALL ;
    FORALL(context,i) {
      for(int j=0;j<count[m[i]];++j) {
        new_base_ptr[m[i]][j] = s[i][j] ;
      }
    } ENDFORALL ;
    GPUstoreAllocateData[alloc_id].template release<Entity>() ;
    GPUstoreAllocateData[alloc_id] = tmp ;

    base_ptr = new_base_ptr ;
    dispatch_notify() ;
  }
  
  int gpumultiMapRepI::pack_size(const  entitySet &eset ) {
    fatal((eset - domain()) != EMPTY);

    int size = 0 ;
    FORALL(eset,i) {
      int cnt = end(i) - begin(i) ;
      size += sizeof(int) ;
      size += sizeof(Entity)*cnt ;
    } ENDFORALL ;
    
    return size ;
  }
  
  int gpumultiMapRepI::estimated_pack_size(const  entitySet &eset ) {
    return 5*eset.size()*sizeof(Entity);
  }

  int gpumultiMapRepI::
  pack_size(const entitySet& e, entitySet& packed) {
    packed = domain() & e ;
    int size = 0 ;
    FORALL(packed, i) {
      int cnt = end(i) - begin(i) ;
      size += sizeof(int) ;
      size += sizeof(Entity)*cnt ;
    } ENDFORALL ;

    return size ;
  }

  void gpumultiMapRepI::pack(void *outbuf, int &position, int &outcount, const entitySet &eset) {
    cerr << "pack should not be called for gpumultiMap" << endl ;
    debugger_() ;
    entitySet :: const_iterator ci;
    for( ci = eset.begin(); ci != eset.end(); ++ci) {
      int vsize    = end(*ci) - begin(*ci);
      MPI_Pack(&vsize, 1, MPI_INT, outbuf, outcount, &position, MPI_COMM_WORLD) ;
      MPI_Pack(begin(*ci), vsize, MPI_INT, outbuf, outcount, &position, MPI_COMM_WORLD) ;
    }
  }
  
  void gpumultiMapRepI::pack(void *outbuf, int &position,
                          int &outcount, const entitySet &eset,
                          const Map& remap) {
    cerr << "pack should not be called for gpumultiMap" << endl ;
    debugger_() ;
    int vsize;
    entitySet :: const_iterator ci;
    for( ci = eset.begin(); ci != eset.end(); ++ci) {
      vsize    = end(*ci) - begin(*ci);
      MPI_Pack(&vsize, 1, MPI_INT, outbuf, outcount, &position, MPI_COMM_WORLD) ;
      std::vector<int> img(vsize) ;
      for(int k=0;k<vsize;++k)
        img[k] = remap[base_ptr[*ci][k]] ;
      MPI_Pack(img.data(), vsize, MPI_INT, outbuf, outcount, &position, MPI_COMM_WORLD) ;
    }
  }
  
  void gpumultiMapRepI::unpack(void *inbuf, int &position, int &insize, const sequence &seq) {
    cerr << "unpack should not be called for gpumultiMap" << endl ;
    debugger_() ;
    int vsize;
    sequence:: const_iterator ci;
    for( ci = seq.begin(); ci != seq.end(); ++ci) {
      MPI_Unpack(inbuf, insize, &position, &vsize, 1, MPI_INT, MPI_COMM_WORLD) ;
      fatal(vsize != end(*ci)-begin(*ci)) ;
      MPI_Unpack(inbuf, insize, &position, begin(*ci), vsize, MPI_INT, MPI_COMM_WORLD) ;
    }
  }   
    
  void gpumultiMapRepI::unpack(void *inbuf, int &position,
                            int &insize, const sequence &seq,
                            const dMap& remap) {
    cerr << "unpack should not be called for gpumultiMap" << endl ;
    debugger_() ;
    int vsize;
    sequence:: const_iterator ci;
    for( ci = seq.begin(); ci != seq.end(); ++ci) {
      MPI_Unpack(inbuf, insize, &position, &vsize, 1, MPI_INT, MPI_COMM_WORLD) ;
      fatal(vsize != end(*ci)-begin(*ci)) ;
      MPI_Unpack(inbuf, insize, &position, begin(*ci), vsize, MPI_INT, MPI_COMM_WORLD) ;
      for(int k=0;k<vsize;++k)
        base_ptr[*ci][k] = remap[base_ptr[*ci][k]] ;
    }
  }   
    
  entitySet gpumultiMapRepI::domain() const {
    return store_domain ;
  }
    
  entitySet gpumultiMapRepI::image(const entitySet &domain) const {
    return defermap->image(domain) ;
  }

  pair<entitySet,entitySet>
  gpumultiMapRepI::preimage(const entitySet &codomain) const  {
    return defermap->preimage(codomain) ;
  }

  storeRepP gpumultiMapRepI::expand(entitySet &out_of_dom, std::vector<entitySet> &ptn) {
    cerr << "expand should not be called for gpumultiMap" << endl ;
    debugger_() ;
    return getRep() ;
  }

  storeRepP gpumultiMapRepI::freeze() {
    cerr << "freeze should not be called for gpumultiMap" << endl ;
    debugger_() ;
    return getRep() ;
  }
  
  storeRepP gpumultiMapRepI::thaw() {
    cerr << "thaw should not be called for gpumultiMap" << endl ;
    debugger_() ;
    return getRep() ;
  }

  storeRepP gpumultiMapRepI::get_map() {
    return this ;
  }
    
  std::ostream &gpumultiMapRepI::Print(std::ostream &s) const {
    cerr << "Print should not be called for gpumultiMap" << endl ;
    debugger_() ;
    s << '{' << domain() << std::endl ;
    FORALL(domain(),ii) {
      s << end(ii)-begin(ii) << std::endl ;
    } ENDFORALL ;
    FORALL(domain(),ii) {
      for(const int *ip = begin(ii);ip!=end(ii);++ip)
        s << *ip << " " ;
      s << std::endl;
    } ENDFORALL ;
    s << '}' << std::endl ;
    return s ;
  }


  std::istream &gpumultiMapRepI::Input(std::istream &s) {
    cerr << "Input should not be called for gpumultiMap" << endl ;
    debugger_() ;
    entitySet e ;
    char ch ;
    
    do ch = s.get(); while(ch==' ' || ch=='\n') ;
    if(ch != '{') {
      std::cerr << "Incorrect Format while reading store" << std::endl ;
      s.putback(ch) ;
      return s ;
    }
    s >> e ;
    store<int> sizes ;
    sizes.allocate(e) ;
    FORALL(e,ii) {
      s >> sizes[ii] ;
    } ENDFORALL ;

    allocate(sizes) ;
        
    FORALL(e,ii) {
      for(int *ip = begin(ii);ip!=end(ii);++ip)
        s >> *ip  ;
    } ENDFORALL ;
            
    do ch = s.get(); while(ch==' ' || ch=='\n') ;
    if(ch != '}') {
      std::cerr << "Incorrect Format while reading store" << std::endl ;
      s.putback(ch) ;
    }
    return s ;
  }

  DatatypeP gpumultiMapRepI::getType() {
    warn(true) ;
    DatatypeP dp ;
    return dp ;
  }
  frame_info gpumultiMapRepI::get_frame_info() {
    cerr << "get_frame_info should not be called for gpumultiMap" << endl ;
    debugger_() ;
    warn(true) ;
    frame_info fi ;
    return fi ;
  }

  void gpumultiMapRepI::copyFrom(const storeRepP &p, entitySet set) {
#ifdef USE_CUDA_RT
    const_multiMap mm(p) ;
    store<int> sizes ;
    entitySet dom = mm.domain() ;
    set &= dom ;
    sizes.allocate(mm.domain()) ;
    FORALL(dom,ii) {
      sizes[ii] = mm[ii].size() ;
    } ENDFORALL ;
    allocate(sizes) ;
    Entity **gpu_base_ptr = get_base_ptr() ;
    fatal(gpu_base_ptr == 0) ;

    int setivals = set.num_intervals() ;
    for(int i=0;i<setivals;++i) {
      int start = set[i].first ;
      int stop = set[i].second ;
      size_t sz = mm[stop].end()-mm[start].begin() ;
      if(sz > 0) {
        // Get pointer for this segment of memory from gpu
        Entity *p = 0;
        cudaError_t err = cudaMemcpy((void *)(&p),gpu_base_ptr+start,
                                     sizeof(Entity *),
                                     cudaMemcpyDeviceToHost) ;
        if(err!= cudaSuccess) {
          cerr << "cudaMemcpy failed in gpumultiMapRepI::copyFrom get ptr" << endl ;
          Loci::Abort() ;
        }
        // Copy map to host 
        err = cudaMemcpy(p,mm[start].begin(),
                         sizeof(Entity)*sz,
                         cudaMemcpyHostToDevice) ;
        if(err!= cudaSuccess) {
          cerr << "cudaMemcpy failed in gpumultiMapRepI::copyFrom" << endl ;
          Loci::Abort() ;
        }
      }
    }
#endif
  }

  store_type gpumultiMapRepI::RepType() const  {
    return GPUMAP ;
  }
  
  void gpumultiMapRepI::readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &usr_eset){
    warn(true) ; 
  } 

#ifdef H5_HAVE_PARALLEL 
  void gpumultiMapRepI::readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &usr_eset, hid_t xfer_plist_id){
    warn(true) ; 
  } 
#endif
  void gpumultiMapRepI::writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &usr_eset) const{
    warn(true) ;
  } 

#ifdef H5_HAVE_PARALLEL 
  void gpumultiMapRepI::writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &usr_eset, hid_t xfer_plist_id) const{
    warn(true) ;
  } 
#endif  
  gpumultiMap::~gpumultiMap() {}

  void gpumultiMap::notification() {
    NPTR<MapType> p(Rep()) ;
    if(p!=0)
      base_ptr = p->get_base_ptr() ;
    warn(p==0) ;
  }

  const_gpumultiMap::~const_gpumultiMap() { }

  void const_gpumultiMap::notification() {
    NPTR<MapType> p(Rep()) ;
    if(p!=0)
      base_ptr = p->get_base_ptr() ;
    warn(p==0) ;
  }

  store_instance::instance_type const_gpumultiMap::access() const
  { return READ_ONLY ; }
    
  namespace {
    rule create_rule(variable sv, variable tv, string qualifier) {
      ostringstream oss ;
      oss << "source(" << sv << ')' ;
      oss << ",target(" << tv << ')' ;
      oss << ",qualifier(" << qualifier << ')' ;
      string sig = oss.str() ;
      rule r(sig) ;
      return r ;
    }
  }

#ifdef USE_CUDA_RT
  int MAXGPUStreamAlloc = 1<<3;
  int GPUStreamAlloc = 0 ;
  
  cudaStream_t streamSet[256] ;
#endif
  int setCudaDevice() {
    static bool GPUDeviceSetup = false ;
    static int dev = -1 ;
    if(GPUDeviceSetup)
      return dev ;
    GPUDeviceSetup = true ;
#ifdef USE_CUDA_RT
    int worldRank, rank;
    MPI_Comm comm;
  
    MPI_Comm_rank(MPI_COMM_WORLD, &worldRank);
  
    MPI_Comm_split_type(
			MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &comm
			);
  
    MPI_Comm_rank(comm, &rank);
  
    pid_t pid = getpid();
  
    int devCount = 0;
    cudaGetDeviceCount(&devCount);
  
    if(devCount > 0) {
      dev = rank%devCount;
      debugout << "MPI rank to device mapping: MPI rank = " << worldRank << ", Local rank = " << rank << " CUDA device = "<< dev<<  ", Process id = "<< pid << endl ;

      cudaSetDevice(dev);
    
      cudaDeviceProp prop ;
      cudaGetDeviceProperties(&prop, dev) ;
      debugout << "Device " << dev << " compute capability: " << prop.major << "." << prop.minor << endl ;
    } else {
      debugout << "devCount=" << devCount << endl ;
    }
  
    MPI_Comm_free(&comm) ;

    debugout << "Initializing CUDA Streams #" << MAXGPUStreamAlloc << endl ;
    for(int i=0;i<MAXGPUStreamAlloc;++i) {
      //      cerr << "creating stream " << i << endl ;
      cudaStreamCreate(&streamSet[i]) ;
    }
    return dev;
#else
    return dev ;
#endif
  }

  rule_db rename_gpu_containers(fact_db  &facts, const rule_db &rdb) {
    rule_db gpu_rdb ;

    variableSet gpuInputs ;
    variableSet gpuOutputs ;
    variableSet gpuReduceParams ;
    variableSet gpuMaps ;
    variableSet inputs  ;
    variableSet outputs = facts.get_typed_variables();
    variableSet reduceParams ;
    ruleSet gpurules, mixedrules ;
    ruleSet rset = rdb.all_rules() ;
    std::map<variable, rule> param2unit ;

    map<variable,ruleSet> vargenerators ;
    for(ruleSet::const_iterator rsi = rset.begin(); rsi != rset.end();++rsi) {
      rule_implP rp = rsi->get_rule_implP() ;

      if(rp == 0) {
        // Not a rule with an implementation so no GPU container
        // types
        gpu_rdb.add_rule(*rsi) ;
        continue ;
      }

      bool hasGPUVar = false ;
      bool hasCPUVar = false ;

      variableSet targets = rsi->targets() ;
      for(variableSet::const_iterator vsi = targets.begin(); vsi !=
            targets.end(); ++vsi) {
        variable vt = vsi->drop_assign() ;
        variable vbase = vt.new_offset(0) ;
        vargenerators[vbase] += *rsi ;
        storeRepP sp = rp->get_store(*vsi) ;
        if(isGPU(sp)) {
          if(isPARAMETER(sp) &&
             (rp->get_rule_class() == rule_impl::UNIT ||
              rp->get_rule_class() == rule_impl::APPLY)) {
            gpuReduceParams += *vsi ;
          } else {
            gpuOutputs += *vsi ;
          }
          hasGPUVar = true ;
        } else {
          if(isPARAMETER(sp) &&
             (rp->get_rule_class() == rule_impl::UNIT ||
              rp->get_rule_class() == rule_impl::APPLY)) {
            reduceParams += *vsi ;
          }
          outputs += *vsi ;
          hasCPUVar = true ;
        }
      }

      variableSet sources = rsi->sources() ;
      for(variableSet::const_iterator vsi = sources.begin(); vsi !=
            sources.end(); ++vsi) {
        storeRepP sp = rp->get_store(*vsi) ;
        if(isGPU(sp)) {
          if(isMAP(sp))
            gpuMaps += *vsi ;
          else
            gpuInputs += *vsi ;
          hasGPUVar = true ;
        } else if(sp != 0) {
          inputs += *vsi ;
          hasCPUVar = true ;
        }
      }
      if(hasGPUVar) {
        if(hasCPUVar) {
          mixedrules += rule(rp) ;
        } else {
          gpurules += rule(rp) ;
        }
      } else {
        gpu_rdb.add_rule(*rsi) ;
      }
    }

    if(mixedrules != EMPTY) {
      for(ruleSet::const_iterator iter = mixedrules.begin();
            iter != mixedrules.end(); ++iter) {
        cerr << "ERROR: rule " << *iter
             << " contains both CPU and GPU containers!" << endl ;
      }
      Loci::Abort() ;
    }

    if(gpurules != EMPTY) {
      int dev = setCudaDevice() ;
      if(dev < 0) {
        cerr << "warning gpu rules but no gpu device" << endl ;
        Loci::Abort() ;
      }
    }

    variableSet loopVarBase ;
    for(auto rsi = gpurules.begin(); rsi != gpurules.end();++rsi) {
      if(rsi->type() == rule::BUILD) {
        //cout << "BUILD: " << *rsi << endl ;
        variableSet targets = rsi->targets() ;
        for(variableSet::const_iterator vsi = targets.begin(); vsi !=
              targets.end(); ++vsi) {
          variable vt = vsi->drop_assign() ;
          variable vbase = vt.new_offset(0) ;
          loopVarBase += vbase ;
        }
      }
      //if(rsi->type() == rule::COLLAPSE) {
      //  cout << "COLLAPSE: " << *rsi << endl ;
      //}
    }
    if(MPI_rank == 0 && loopVarBase!=EMPTY)
      cout << "gpu looping vars = " << loopVarBase <<endl ;

    ruleSet processed ;

    for(auto vi = loopVarBase.begin(); vi != loopVarBase.end(); ++vi) {
      ruleSet generators = vargenerators[*vi] ;
      for(auto ri = generators.begin(); ri != generators.end(); ++ri) {
        if(!gpurules.inSet(*ri)) {
          cerr << "rule "<< *ri << " should generate a gpu variable"
               << endl ;
          processed += *ri ;
          continue ;
        }
        if(processed.inSet(*ri))
          continue ;
        processed += *ri ;
        rule_implP rp = ri->get_rule_implP() ;

        map<variable,variable> vm ;
        variableSet targets = ri->targets() ;
        gpuInputs -= targets ;
        gpuOutputs -= targets ;
        gpuReduceParams -= targets ;
        for(auto vsi = targets.begin(); vsi != targets.end(); ++vsi) {
          variable vt = vsi->drop_assign() ;
          variable vbase = vt.new_offset(0) ;

          storeRepP sp = rp->get_store(*vsi) ;

          if(sp!=0) {
            if((rp->get_rule_class() == rule_impl::UNIT ||
                rp->get_rule_class() == rule_impl::APPLY) &&
               isPARAMETER(sp)) {
              gpuReduceParams += vbase ;
              vm[*vsi] = makeREDUCEVAR(makeGPUVAR(*vsi)) ;
            } else {
              gpuOutputs += vbase ;
              vm[*vsi] = makeGPUVAR(*vsi) ;
            }
          } else {
            vm[*vsi] = *vsi ;
          }
        }

        variableSet sources = ri->sources() ;
        for(auto vsi = sources.begin(); vsi != sources.end(); ++vsi) {
          storeRepP sp = rp->get_store(*vsi) ;
          if(sp!=0) {
            vm[*vsi] = makeGPUVAR(*vsi) ;
          } else {
            vm[*vsi] = *vsi ;
          }
        }

        rp->rename_vars(vm) ;
        rule r = rule(rp) ;
        gpu_rdb.add_rule(r) ;
      }
    }
    gpurules -= processed ;

    for(ruleSet::const_iterator rsi = gpurules.begin(); rsi != gpurules.end();++rsi) {
      rule_implP rp = rsi->get_rule_implP() ;

      map<variable,variable> vm ;
      variableSet targets = rsi->targets() ;
      for(variableSet::const_iterator vsi = targets.begin(); vsi !=
            targets.end(); ++vsi) {
        storeRepP sp = rp->get_store(*vsi) ;

        if(sp!=0) {
          if((rp->get_rule_class() == rule_impl::UNIT ||
              rp->get_rule_class() == rule_impl::APPLY) &&
             isPARAMETER(sp)) {
            vm[*vsi] = makeGPUVAR(makeREDUCEVAR(*vsi)) ;
          } else {
            vm[*vsi] = makeGPUVAR(*vsi) ;
          }
        } else {
          vm[*vsi] = *vsi ;
        }
      }
      variableSet sources = rsi->sources() ;
      for(variableSet::const_iterator vsi = sources.begin(); vsi !=
            sources.end(); ++vsi) {
        storeRepP sp = rp->get_store(*vsi) ;
        if(sp!=0) {
          vm[*vsi] = makeGPUVAR(*vsi) ;
        } else {
          vm[*vsi] = *vsi ;
        }
      }
      rp->rename_vars(vm) ;
      gpu_rdb.add_rule(rule(rp)) ;
    }

    if(gpuMaps != EMPTY && MPI_rank==0)
      cout << "gpuMaps = " << gpuMaps << endl ;
    //cout << "inputs = " << inputs << endl ;
    //cout << "outputs = " << outputs << endl ;
    //cout << "gpuInputs = " << gpuInputs << endl ;
    //cout << "gpuOutputs = " << gpuOutputs << endl ;
    //cout << "gpuReduceParams = " << gpuReduceParams << endl ;

    if((gpuReduceParams - reduceParams) != EMPTY) {
      cerr << "gpu unit/apply on params must also have cpu unit rule" << endl ;
      Loci::Abort() ;
    }

    variableSet cpu2gpu = gpuInputs ;
    cpu2gpu -= gpuOutputs ;
    cpu2gpu &= outputs ;

    variableSet gpu2cpu = inputs ;
    gpu2cpu -= outputs ;
    gpu2cpu &= gpuOutputs ;

    variableSet globalreduce = gpuReduceParams ;
    globalreduce &= reduceParams ;

    variableSet overlap = cpu2gpu ;
    overlap &= gpu2cpu ;
    if(overlap != EMPTY) {
      cerr << "warning, loops formed in interactions between gpu and cpu kernels" << endl ;
      cerr << "offending variables are " << overlap << endl ;
    }

    for(variableSet::const_iterator vsi = cpu2gpu.begin(); vsi !=
          cpu2gpu.end(); ++vsi) {
      rule r = create_rule(*vsi,makeGPUVAR(*vsi),"cpu2gpu") ;
      gpu_rdb.add_rule(r) ;
      //cout << "r=" << r << endl ;
    }

    for(variableSet::const_iterator vsi = gpuMaps.begin(); vsi !=
          gpuMaps.end(); ++vsi) {
      rule r = create_rule(*vsi,makeGPUVAR(*vsi),"map2gpu") ;
      gpu_rdb.add_rule(r) ;
      //cout << "r=" << r << endl ;
    }

    for(variableSet::const_iterator vsi = gpu2cpu.begin(); vsi !=
          gpu2cpu.end(); ++vsi) {
      rule r = create_rule(makeGPUVAR(*vsi),*vsi,"gpu2cpu") ;
      gpu_rdb.add_rule(r) ;
      //cout << "r=" << r << endl ;
    }

    for(variableSet::const_iterator vsi = globalreduce.begin();
          vsi != globalreduce.end(); ++vsi) {
      variable cpuvar = *vsi ;
      variable cpupartvar = makeREDUCEVAR(cpuvar) ;
      variable gpupartvar = makeGPUVAR(cpupartvar) ;

      rule r = create_rule(gpupartvar,cpupartvar,"gpu2cpu") ;
      gpu_rdb.add_rule(r) ;

      storeRepP cpuvar_type(0) ;
      CPTR<joiner> join_op(0) ;

      // Search through cpu unit/apply rules that produce the cpu reduction
      // variable. The type provided by the cpu unit rule is used as store type
      // for the cpu partial variable. The joiner provided by the first cpu
      // apply rule in the ruleSet is used to set joiner for combining cpu
      // partial variable with cpu reduction variable.
      std::map<variable, ruleSet>::const_iterator v2rsi = vargenerators.find(cpuvar) ;
      if(v2rsi != vargenerators.end()) {
        for(ruleSet::const_iterator rsi = v2rsi->second.begin();
            rsi != v2rsi->second.end(); ++rsi) {
          if(rsi->type() != rule::INTERNAL) {
            rule_implP rp = rsi->get_rule_implP() ;
            if(rp->get_rule_class() == rule_impl::UNIT) {
              if(cpuvar_type == 0) {
                storeRepP sp = rp->get_store(cpuvar) ;
                if(!isGPU(sp)) {
                  cpuvar_type = sp ;
                }
              }
            } else if(rp->get_rule_class() == rule_impl::APPLY) {
              if(join_op == 0) {
                CPTR<joiner> join = rp->get_joiner() ;
                if(join != 0) {
                  storeRepP sp = join->getTargetRep() ;
                  if(!isGPU(sp)) {
                    join_op = join->clone() ;
                  }
                }
              }
            }
          }
        }
      }

      // Not having a cpu unit rule for a gpu reduction variable is an error.
      // In this case, the scheduler will subsequently fail because it cannot
      // determine the type the partial reduction variable.
      if(cpuvar_type == 0) {
        cerr << "no cpu unit rule for gpu reduction variable " << cpuvar << endl ;
        Loci::Abort() ;
      }

      // Not having a cpu apply rule for a gpu reduction variable is an error.
      // The joiner needs to be compatible with the cpu parameters.
      if(join_op == 0) {
        cerr << "no cpu apply rule for gpu reduction variable " << cpuvar << endl ;
        Loci::Abort() ;
      }

      // Create a special apply rule to combine the gpu partial reduction
      // variable with the cpu reduction variable, which then completes the
      // reduction across all MPI ranks.
      gpu2cpu_param_apply_rule * rapply = new gpu2cpu_param_apply_rule(
        cpuvar.str(), cpupartvar.str(), cpuvar_type, join_op
      ) ;
      gpu_rdb.add_rule(rapply) ;
    }

    return gpu_rdb ;
  }

  void gpu2cpu_compiler::set_var_existence(fact_db &facts, sched_db &scheds) {
    //    existential_rule_analysis(r,facts, scheds) ;
    variable vin = *r.sources().begin() ;
    variable vout = *r.targets().begin() ;

    entitySet dom = scheds.variable_existence(vin) ;
    scheds.set_existential_info(vout,r,dom) ;
  }

  void gpu2cpu_compiler::process_var_requests(fact_db &facts, sched_db &scheds) {
    variable vin = *r.sources().begin() ;
    variable vout = *r.targets().begin() ;
    entitySet exec_seq = scheds.get_variable_request(r,vout) ;
    scheds.variable_request(vin,exec_seq) ;
    //entitySet exec_seq = process_rule_requests(r,facts, scheds) ;
    scheds.update_exec_seq(r, exec_seq);
  }

  executeP gpu2cpu_compiler::
  create_execution_schedule(fact_db &facts,sched_db &scheds) {
    entitySet exec_seq = scheds.get_exec_seq(r) ;
    variable vgpu = *r.sources().begin() ;
    storeRepP p = facts.get_variable(vgpu)->getRep() ;
    gpuRepP gp = gpuRepP(p) ; 
    variable vcpu = *r.targets().begin() ;
    storeRepP cp = facts.get_variable(vcpu) ;
    executeP execute = executeP(new execute_gpu2cpu_copy(r,gp,cp,exec_seq)) ;
    return execute;
  }

  void cpu2gpu_compiler::set_var_existence(fact_db &facts, sched_db &scheds) {
    variable vin = *r.sources().begin() ;
    variable vout = *r.targets().begin() ;

    entitySet dom = scheds.variable_existence(vin) ;
    scheds.set_existential_info(vout,r,dom) ;
    //    existential_rule_analysis(r,facts, scheds) ;
  }

  void cpu2gpu_compiler::process_var_requests(fact_db &facts, sched_db &scheds) {
    variable vin = *r.sources().begin() ;
    variable vout = *r.targets().begin() ;
    entitySet exec_seq = scheds.get_variable_request(r,vout) ;
    scheds.variable_request(vin,exec_seq) ;
    //    entitySet exec_seq = process_rule_requests(r,facts, scheds) ;
    scheds.update_exec_seq(r, exec_seq);
  }

  executeP cpu2gpu_compiler::
  create_execution_schedule(fact_db &facts,sched_db &scheds) {
    entitySet exec_seq = scheds.get_exec_seq(r) ;
    variable vgpu = *r.targets().begin() ;
    storeRepP p = facts.get_variable(vgpu)->getRep() ;
    gpuRepP gp = gpuRepP(p) ; 
    variable vcpu = *r.sources().begin() ;
    storeRepP cp = facts.get_variable(vcpu);
    
    executeP execute = executeP(new execute_cpu2gpu_copy(r,gp,cp,exec_seq)) ;
    return execute;
  }

  void map2gpu_compiler::set_var_existence(fact_db &facts, sched_db &scheds) {
    //    existential_rule_analysis(r,facts, scheds) ;
    //    cerr << "synonym variable in map2gpu_compiler, r=" << r << endl ;
    variable cpumap = *r.sources().begin() ;
    variable gpumap = *r.targets().begin() ;

    NPTR<gpuMapRep> gpurep = NPTR<gpuMapRep>(facts.get_variable(gpumap)->getRep()) ;
    MapRepP cpurep = MapRepP(facts.get_variable(cpumap)->getRep()) ;
    //    cerr << "cpumap = " << cpumap << " gpumap = " << gpumap
    //	 << " cpuptr=" << ((cpurep!=0)?"exist":"zero") 
    //	 << " gpuptr=" << ((gpurep!=0)?"exist":"zero") << endl ;
    
    
    gpurep->setDeferMap(cpurep) ;
  }

  void map2gpu_compiler::process_var_requests(fact_db &facts, sched_db &scheds) {
    //    entitySet exec_seq = process_rule_requests(r,facts, scheds) ;
    //    scheds.update_exec_seq(r, exec_seq);
  }

  executeP map2gpu_compiler::
  create_execution_schedule(fact_db &facts,sched_db &scheds) {
    entitySet exec_seq = scheds.get_exec_seq(r) ;
    variable vgpu = *r.targets().begin() ;
    MapRepP p = MapRepP(facts.get_variable(vgpu)->getRep()) ;
    gpuMapRepP gp = gpuMapRepP(p) ; 
    variable vcpu = *r.sources().begin() ;
    storeRepP sp = facts.get_variable(vcpu) ;
    exec_seq = sp->domain() ;
    executeP execute = executeP(new execute_map2gpu_copy(r,gp,sp,exec_seq)) ;
    return execute;
  }

  void execute_gpuSync::execute(fact_db &facts, sched_db &scheds) {
#ifdef USE_CUDA_RT
    cudaDeviceSynchronize() ;
#endif
  }
  void execute_gpuSync::Print(ostream &s) const {
    s << "GPU Sync: " << vars << endl ;
  }
  void execute_gpu2cpu_copy::execute(fact_db &facts, sched_db &scheds) {
    gpuvar->copyTo(cpuvar,copyset) ;
  }

  void execute_gpu2cpu_copy::Print(ostream &s) const {
    printIndent(s) ;
    s << r << " over sequence " ;
    if(verbose || copyset.num_intervals() < 4) {
      s << copyset << endl ;
    } else {
      s << "[ ... ], l=" << copyset.size() << endl ;
    }
  }

  void execute_gpu2cpu_copy::dataCollate(collectData &data_collector) const {
    //    ostringstream oss ;
    //    oss << "rule: "<<rule_tag ;
    //
    //    data_collector.accumulateTime(timer,EXEC_COMPUTATION,osstr()) ;
  }

  void execute_cpu2gpu_copy::execute(fact_db &facts, sched_db &scheds) {
    gpuvar->copyFrom(cpuvar,copyset) ;
  }

  void execute_cpu2gpu_copy::Print(ostream &s) const {
    printIndent(s) ;
    s << r << " over sequence " ;
    if(verbose || copyset.num_intervals() < 4) {
      s << copyset << endl ;
    } else {
      s << "[ ... ], l=" << copyset.size() << endl ;
    }
  }

  void execute_cpu2gpu_copy::dataCollate(collectData &data_collector) const {
    //    ostringstream oss ;
    //    oss << "rule: "<<rule_tag ;
    //
    //    data_collector.accumulateTime(timer,EXEC_COMPUTATION,oss.str()) ;
  }

  void execute_map2gpu_copy::execute(fact_db &facts, sched_db &scheds) {
    //    cerr << "copy map r=" << r << " set=" << copyset << endl ;
    gpuvar->allocate(copyset) ;
    gpuvar->copyFrom(cpuvar,copyset) ;
  }

  void execute_map2gpu_copy::Print(ostream &s) const {
    printIndent(s) ;
    s << r << " over sequence " ;
    if(verbose || copyset.num_intervals() < 4) {
      s << copyset << endl ;
    } else {
      s << "[ ... ], l=" << copyset.size() << endl ;
    }
  }

  void execute_map2gpu_copy::dataCollate(collectData &data_collector) const {
    //    ostringstream oss ;
    //    oss << "rule: "<<rule_tag ;
    //
    //    data_collector.accumulateTime(timer,EXEC_COMPUTATION,oss.str()) ;
  }
  
  void CUDAReduceMap(const_Map &minput,entitySet dom,
                     CUDAReduceMapInfo &blockmap) {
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

    // Now divide work into 64 thread block segments based on
    // contiguous target numbering.
#ifdef VERBOSE
    Loci::debugout << "counts.size()=" << counts.size() << std::endl ;
#endif
    vector<int> block_starts;
    for(size_t i=0;i<counts.size();) {
      block_starts.push_back(i) ;
      int block_next = maplist[offsets[i]].first+64 ;
      if(i+64 < counts.size() &&maplist[offsets[i+64]].first == block_next) {
        i += 64 ;
      } else {
        size_t next = i ;
        for(size_t j=i+1;j < min(counts.size(),i+64);++j) {
          if(maplist[offsets[j]].first >= block_next) {
            next = j ;
            break ;
          }
        }
        if(next == i)
          i+= 64 ;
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
    vector<Loci::Array<int,64> > blockedmap(totsize) ;
    // Now fill in map
    for(size_t i=0;i<block_starts.size()-1;++i) {
      int block_target_base = block_base[i] ;
      // First fill in the map with negative one sentinels
      for(int j=0;j<block_maxsz[i];++j)
        for(int k=0;k<64;++k)
          blockedmap[block_offsets[i]+j][k] = -1 ;
      //Now loop over blocked map inserting data into the blockedmap
#ifdef VERBOSE
      Loci::debugout << "#"<< i << ",end" << block_base[i+1] << "m" << maplist[offsets[block_starts[i]]].first << std::endl ;
#endif
      for(int j=block_starts[i];size_t(j+1) < offsets.size() && maplist[offsets[j]].first < block_base[i+1];
          j++) {
        FATAL(j >= block_starts[i]+64) ;
        int thread = maplist[offsets[j]].first-block_target_base ;
        FATAL(thread >= 64 || thread < 0) ;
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
        for(int j=0;j<64;++j) {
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

}

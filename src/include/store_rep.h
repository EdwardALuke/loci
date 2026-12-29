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
#ifndef STORE_REP_H
#define STORE_REP_H

#include <Config/conf.h>

// Alignment for store allocation (0x40 makes allocations aligned with 1024
// boundaries.  Comment this out to disable alignment
#define STORE_ALIGN_SIZE (0x40)

#include <unistd.h>
#include <Tools/debug.h>
#include <Tools/nptr.h>
#include <entitySet.h>
#include <istream>
#include <ostream>
#include <type_traits>
#include <cstring>
#include <memory>
#include <algorithm>

#include <data_traits.h>
#include <mpi.h>
#include <vector>
#include <partition.h>

namespace Loci {

  struct storeAllocateInfo {
    void *alloc_ptr1 ;
    void *alloc_ptr2 ;
    void *base_ptr ;
    int base_offset ;
    int size ;
    size_t allocated_size ;
    bool allocated ;
    entitySet allocset ;
    storeAllocateInfo():alloc_ptr1(0),alloc_ptr2(0),base_ptr(0),base_offset(0),size(0),allocated_size(0),allocated(false) {allocset=EMPTY ;}

    template<class T> void release() {
      if(alloc_ptr1!=0) {
#ifdef STORE_ALIGN_SIZE
	// Call placement delete
	if(!std::is_trivially_default_constructible<T>::value) {
	  T *p = (T *) base_ptr ;
	  for(size_t i=0;i<allocated_size;++i)
	    p[i].~T() ;
	}
	free(alloc_ptr1) ;
	if(alloc_ptr2 != 0)
	  free(alloc_ptr2) ;
#else
	delete[] (T *)alloc_ptr1 ;
	if(alloc_ptr2!=0)
	  delete[] alloc_ptr2 ;
#endif
	alloc_ptr1 = 0 ;
	alloc_ptr2 = 0 ;
	base_ptr = 0 ;
	base_offset = 0 ;
	allocated_size = 0 ;
      }
    }

    template<class T> void allocBasic(const entitySet &eset, int sz) {
      // if the pass in is EMPTY, we delete the previous allocated memory
      // this equals to free the memory
      if( eset == EMPTY ) {
	if(alloc_ptr1 != 0) {
#ifdef STORE_ALIGN_SIZE
	  // Call placement delete
	  if(!std::is_trivially_default_constructible<T>::value) {
	    T *p = ((T *) base_ptr) ;
	    for(size_t i=0;i<allocated_size;++i)
	      p[i].~T() ;
	  }
	  free(alloc_ptr1) ;
#else
	  delete[] (T *)alloc_ptr1 ;
#endif
	}
	alloc_ptr1 = 0 ;
	base_ptr = 0 ;
	size=sz ;
	base_offset=0 ;
	allocated_size = 0 ;
	allocset = eset ;
	return ;
      }

      int_type old_range_min = allocset.Min() ;
      int_type old_range_max = allocset.Max() ;
      int_type new_range_min = eset.Min() ;
      int_type new_range_max = eset.Max() ;

      // if the old range and the new range are equal, nothing
      // needs to be done, just return
      if( (old_range_min == new_range_min) &&
	  (old_range_max == new_range_max)) {
	allocset = eset ;
	//	cerr << "doing nothing... allocset=" << allocset << ", eset=" << eset  << endl ;
	return ;
      }

      // is there any overlap between the old and the new domain?
      // we copy the contents in the overlap region to the new
      // allocated storage
      entitySet ecommon = allocset & eset ;

#ifdef STORE_ALIGN_SIZE
      size_t alloc_size = (new_range_max-new_range_min+1)*sz ;
      T * tmp_alloc_pointer = (T *) malloc(sizeof(T)*(alloc_size)+(STORE_ALIGN_SIZE)) ;
      T* tmp_base_ptr = tmp_alloc_pointer ; 
      T* tmp_base_algn = (T *) ((uintptr_t) tmp_base_ptr & ~(uintptr_t)(STORE_ALIGN_SIZE-1)) ;
      if(tmp_base_ptr !=tmp_base_algn) 
	tmp_base_ptr = (T *) ((uintptr_t) tmp_base_algn+(uintptr_t)STORE_ALIGN_SIZE) ;
      // Call placement new
      if(!std::is_trivially_default_constructible<T>::value) {
	for(size_t i=0;i<alloc_size;++i) {
	  new(&tmp_base_ptr[i]) T() ;
	}
      }
#else
      T* tmp_alloc_pointer = new T[new_range_max - new_range_min + 1] ;
      T* tmp_base_ptr = tmp_alloc_pointer ; 
#endif
      if(sz == size) {
	T *p = ((T *) base_ptr)  ;
      // if ecommon == EMPTY, then nothing is done in the loop
	FORALL(ecommon,ii) {
	  for(int i=0;i<sz;++i)
	    tmp_base_ptr[ii-new_range_min*sz+i] = p[ii-base_offset*sz+i] ;
	} ENDFORALL ;
      }


#ifdef STORE_ALIGN_SIZE
      // Call placement delete
      if(!std::is_trivially_default_constructible<T>::value) {
	T *p = (T *) base_ptr ;
	for(size_t i=0;i<allocated_size;++i) 
	  p[i].~T() ;
      }
      if(alloc_ptr1)
      	free(alloc_ptr1) ;
#else
      if(alloc_ptr1)
	delete [] (T *)alloc_ptr1 ;
#endif
      alloc_ptr1 = tmp_alloc_pointer ;
      base_ptr = tmp_base_ptr ;
      base_offset = new_range_min ;
      allocated_size = alloc_size ;
      size = sz ;
      allocset = eset ;
      return ;
    }

    // elist is the list of entities (in increasing order)
    // clist is the list of size for each of these entities
    // ptn is the final allocated size
    template<class T> void allocMulti(const storeAllocateInfo &count,
				      entitySet ptn) {
      if(count.base_ptr ==0)
	return ; // count must be valid
      size_t sum = 0 ;
      entitySet context = ptn & count.allocset ;
      FORALL(context,ii) {
	sum += ((int *)count.base_ptr)[ii-count.base_offset] ;
      } ENDFORALL ;

      size_t npntrs = 0 ;
      if(ptn != EMPTY)
	npntrs = (ptn.Max()-ptn.Min()+2) ; // Always allocate one more so
      // we can get the size of the last element.
      // Ok, alloc_ptr1 is the pointer allocated for the data
      // alloc_ptr2 is the pointer allocated for the pointer array
      // this will be used for accessing data in the multiStore
      // The base_ptr will be used to call the in place constructor/destructor
      // for the type allocation
      T * tmp_alloc_ptr1 = 0 ;
      T * tmp_base_ptr = 0 ;
      T ** tmp_alloc_ptr2 = 0 ;
      size_t tmp_allocated_sz = sum + 1 ; 
      
#ifdef STORE_ALIGN_SIZE
      tmp_alloc_ptr1 = (T *) malloc(sizeof(T)*tmp_allocated_sz +(STORE_ALIGN_SIZE)) ;
      tmp_base_ptr = tmp_alloc_ptr1 ;
      T * tmp_base_algn = (T *) ((uintptr_t) tmp_base_ptr & ~(uintptr_t)(STORE_ALIGN_SIZE-1)) ;
      if(tmp_base_ptr !=tmp_base_algn) 
	tmp_base_ptr = (T *) ((uintptr_t) tmp_base_algn+(uintptr_t)STORE_ALIGN_SIZE) ;
      // Call placement new
      if(!std::is_trivially_default_constructible<T>::value) {
	for(size_t i=0;i<tmp_allocated_sz;++i) {
	  T * p = tmp_base_ptr + i ;
	  new(p) T() ;
	} ;
      }
      tmp_alloc_ptr2 = (T **) malloc(sizeof(T*)*npntrs) ;
      int tmp_base_offset = ptn.Min() ;
      if(ptn==EMPTY)
	tmp_base_offset = 0 ;
#else
      tmp_alloc_ptr1 = new T[allocated_sz] ;
      tmp_base_ptr = tmp_alloc_ptr1 ;
      tmp_alloc_ptr2 = new (T *)[npntrs] ;
#endif      
      size_t loc = 0 ;
      FORALL(ptn,ii) {
	tmp_alloc_ptr2[ii-tmp_base_offset] = tmp_base_ptr+loc ;
	if(count.allocset.inSet(ii))
	  loc += ((int *)count.base_ptr)[ii-count.base_offset] ;
	tmp_alloc_ptr2[ii-tmp_base_offset+1] = tmp_base_ptr+loc ;
      } ENDFORALL ;

      // release existing memory
      release<T>() ;
      
      alloc_ptr1 = tmp_alloc_ptr1 ;
      alloc_ptr2 = tmp_alloc_ptr2 ;
      base_ptr = tmp_base_ptr ;
      base_offset = tmp_base_offset ;
      allocated_size = tmp_allocated_sz ;
      size = -1 ;
      allocset = ptn ;
      return ;
    }
    
  } ;



  extern std::vector<storeAllocateInfo> storeAllocateData ;

  extern int getStoreAllocateID() ;
  extern void releaseStoreAllocateID(int id) ;


  
  
  enum store_type { STORE, PARAMETER, MAP, CONSTRAINT, BLACKBOX,
                    GPUSTORE, GPUPARAMETER, GPUMAP, GPUBLACKBOX, ABSTRACTSTORE } ;

  class Map ;
  class dMap ;
  class storeRep ;

  typedef NPTR<storeRep> storeRepP ;
  typedef const_NPTR<storeRep> const_storeRepP ;
  
  struct frame_info {
    int is_stat ; 
    int size ;
    std::vector<int> first_level ;
    std::vector<int> second_level ;
    frame_info() {
      is_stat = 0 ;
      size = 0 ;
    }
    frame_info(int a , int b) {
      is_stat = a ;
      size = b ;
      
    }
    frame_info(int a , int b, std::vector<int> c, std::vector<int> d) {
      is_stat = a ;
      size = b ;
      
      first_level = c ;
      second_level = d ;
    } 
    frame_info(const frame_info &fi) { 
      is_stat = fi.is_stat ;
      size = fi.size ;
      if(!size)
	first_level = fi.first_level ;
      if(is_stat) 
	second_level = fi.second_level ;
    }
    
    frame_info &operator = (const frame_info &fi) { 
      is_stat = fi.is_stat ;
      size = fi.size ;
      if(!size) 
	first_level = fi.first_level ;
      if(is_stat)
	second_level = fi.second_level ;
      
      return *this ;
    }
  } ;

  // temporary feature flag
#define LOCI_USING_SET_PARTITION

  class  entityPartitionInfo ;
  class  filePartitionInfo ;
  class  globalPartitionInfo ;

  /// A convenience pointer to the data partitioner interface
  typedef std::shared_ptr<entityPartitionInfo> entityPartitionInfoP ;
  /// A convenience pointer to the file partition info interface
  typedef std::shared_ptr<filePartitionInfo> filePartitionInfoP ;
  /// A convenience pointer to the global partition info interface
  typedef std::shared_ptr<globalPartitionInfo> globalPartitionInfoP ;
  
  class storeRep : public NPTR_type {
    int domainKeySpace ;
  protected:
    int alloc_id ;
    entityPartitionInfoP ptn ;
    filePartitionInfoP file_ptn ;
    globalPartitionInfoP global_ptn ;
  public:
    storeRep():domainKeySpace(0),alloc_id(-1),ptn(0),file_ptn(0),global_ptn(0) {}
    virtual ~storeRep() ;
    virtual int get_alloc_id() const { return alloc_id ; }
    virtual void allocate(const entitySet &p) = 0 ;
    virtual void shift(int_type offset) = 0 ;
    virtual void set_elem_size(int sz) ;
    virtual void setIsMat(bool im){};//for storeVecRep 
    virtual storeRep *new_store(const entitySet &p) const = 0 ;
    virtual storeRep *new_store(const entitySet &p, const int* cnt) const = 0 ;
    // the remap method merely renumbers the container
    // according to the passed in map
    virtual storeRepP remap(const dMap &m) const = 0 ;
    // the freeze method converts a dynamic container to
    // a static one. For already static container,
    // its Rep() is returned    
    virtual storeRepP freeze() = 0 ;
    // the thaw method converts a static container to
    // a dynamic one. For already dynamic container,
    // its Rep() is returned ;
    virtual storeRepP thaw() = 0 ;
    virtual void copy(storeRepP &st, const entitySet &context) = 0 ;
    virtual void gather(const dMap &m, storeRepP &st,
                        const entitySet &context) = 0 ;
    virtual void scatter(const dMap &m, storeRepP &st,
                         const entitySet &context) = 0 ;
    virtual int pack_size(const entitySet &e) = 0;
     virtual int estimated_pack_size(const entitySet &e) = 0;
    // this function also sets a domain that can actually be packed
    // in other words, the passed in domain "e" can contain
    // entities outside the store domain, the "packed" sets
    // the entities that can be packed.
    virtual int pack_size(const entitySet& e, entitySet& packed) = 0 ;
    virtual void pack(void *ptr, int &loc, int &size,  const entitySet &e) = 0 ;
    virtual void unpack(void *ptr, int &loc, int &size, const sequence &seq) = 0 ;
    virtual store_type RepType() const = 0 ;
    virtual std::ostream &Print(std::ostream &s) const = 0 ;
    virtual std::istream &Input(std::istream &s) = 0 ;
    virtual void readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en) = 0;
    virtual void writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &en) const = 0;
#ifdef H5_HAVE_PARALLEL
    virtual void readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en, hid_t xfer_plist_id) = 0;
    virtual void writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet &en, hid_t xfer_plist_id) const = 0;
#endif
    virtual entitySet domain() const = 0 ;
    virtual storeRepP getRep() ;
    virtual storeRepP getRep() const ;
    virtual  DatatypeP getType() = 0 ;
    virtual frame_info get_frame_info() = 0 ;
    virtual int getDomainKeySpace() const { return domainKeySpace ; }
    virtual void setDomainKeySpace(int v) { domainKeySpace = v ; }
    virtual void setPartitionInfo(entityPartitionInfoP p) { ptn = p ; }
    virtual entityPartitionInfoP getPartitionInfo() const { return ptn; }
    virtual void setFilePartitionInfo(filePartitionInfoP p) { file_ptn = p ; }
    virtual filePartitionInfoP getFilePartitionInfo() const { return file_ptn; }
    virtual void setGlobalPartitionInfo(globalPartitionInfoP p) { global_ptn = p ; }
    virtual globalPartitionInfoP getGlobalPartitionInfo() const { return global_ptn; }
  } ;


  class store_instance : public eventNotify {
    friend class store_ref ;
    storeRepP rep ;
  public:
    int getDomainKeySpace() const { return rep->getDomainKeySpace() ; }
    void setDomainKeySpace(int v) { rep->setDomainKeySpace(v) ; }
    enum instance_type { READ_WRITE, READ_ONLY } ;
    void setRep(const storeRepP &p)
    { rep = p ; rep->setPartitionInfo(p->getPartitionInfo()) ;
      rep->setFilePartitionInfo(p->getFilePartitionInfo()) ;
      rep->setGlobalPartitionInfo(p->getGlobalPartitionInfo()) ;
      rep.set_notify(this); notification() ; }
    storeRepP Rep() { return rep->getRep(); }
    storeRepP Rep() const { return rep->getRep(); }
    storeRepP getRep() {return rep->getRep() ;}
    storeRepP getRep() const {return rep->getRep() ;}
    virtual instance_type access() const ;
  } ;
  
  class store_ref : public store_instance, public storeRep {
  public:
    store_ref() {}
    store_ref(storeRepP &p) { setRep(p); }
    virtual ~store_ref() ;
    
    store_ref &operator=(storeRepP &p) {
      setRep(p) ;
      return *this ;
    }
        
    store_ref &operator=(const store_ref &sr) {
      setRep(sr.rep) ;
      return *this ;
    }

    virtual int get_alloc_id() const ;
    virtual void allocate(const entitySet &ptn) ;
    virtual void shift(int_type offset) ;
    virtual storeRep *new_store(const entitySet &p) const ;
    virtual storeRep *new_store(const entitySet &p, const int* cnt) const ;
    virtual storeRepP remap(const dMap &m) const ;
    virtual storeRepP freeze() ;
    virtual storeRepP thaw() ;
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
    
    virtual store_type RepType() const ;
    virtual std::ostream &Print(std::ostream &s) const ;
    virtual std::istream &Input(std::istream &s) ;
    virtual void readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en) {
      Rep()->readhdf5(group_id, dataspace, dataset, dimension, name, fi, en);
    };
    virtual void writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet& en) const {
      Rep()->writehdf5(group_id, dataspace, dataset, dimension, name, en);
    };
#ifdef H5_HAVE_PARALLEL
    virtual void readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en, hid_t xfer_plist_id) {
      Rep()->readhdf5P(group_id, dataspace, dataset, dimension, name, fi, en, xfer_plist_id);
    };
    virtual void writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet& en, hid_t xfer_plist_id) const {
      Rep()->writehdf5P(group_id, dataspace, dataset, dimension, name, en, xfer_plist_id);
    };
#endif
    virtual entitySet domain() const ;
    virtual storeRepP getRep() ;
    virtual storeRepP getRep() const ;
    virtual void notification() ;
    virtual DatatypeP getType() {
     return  Rep()->getType() ;
    }
    virtual frame_info get_frame_info() {
      return Rep()->get_frame_info() ;
    }
    virtual int getDomainKeySpace() const { return Rep()->getDomainKeySpace() ; }
    virtual void setDomainKeySpace(int v) { Rep()->setDomainKeySpace(v) ; }
    virtual void setPartitionInfo(entityPartitionInfoP p) {
      ptn = p ; Rep()->setPartitionInfo(p) ;
    }
    virtual entityPartitionInfoP getPartitionInfo() const {
      return Rep()->getPartitionInfo();
    }
    virtual void setFilePartitionInfo(filePartitionInfoP p) {
      file_ptn = p ; Rep()->setFilePartitionInfo(p) ;
    }
    virtual filePartitionInfoP getFilePartitionInfo() const {
      return Rep()->getFilePartitionInfo();
    }
    virtual void setGlobalPartitionInfo(globalPartitionInfoP p) {
      global_ptn = p ; Rep()->setGlobalPartitionInfo(p) ;
    }
    virtual globalPartitionInfoP getGlobalPartitionInfo() const {
      return Rep()->getGlobalPartitionInfo();
    }
    
  } ;
  typedef NPTR<store_ref> store_refP ;

  inline bool isSTORE(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::STORE) ||
			 (rep->RepType() == Loci::GPUSTORE))) ;
  }
  inline bool isMAP(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::MAP) ||
			 (rep->RepType() == Loci::GPUMAP))) ;
  }
  inline bool isPARAMETER(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::PARAMETER) ||
			 (rep->RepType() == Loci::GPUPARAMETER))) ;
  }
  inline bool isCONSTRAINT(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::CONSTRAINT))) ;
  }
  inline bool isBLACKBOX(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::BLACKBOX) ||
                         (rep->RepType() == Loci::GPUBLACKBOX))) ;
  }

  inline bool isGPU(const storeRepP &rep) {
    return (rep != 0 && ((rep->RepType() == Loci::GPUSTORE) ||
			 (rep->RepType() == Loci::GPUMAP) ||
			 (rep->RepType() == Loci::GPUPARAMETER) ||
                         (rep->RepType() == Loci::GPUBLACKBOX))) ;
  }


  class abstractStoreRepI : public storeRep {
    storeRepP defer_rep ;

  public:
    abstractStoreRepI() {
      defer_rep = storeRepP(0) ;
    }
    abstractStoreRepI(const entitySet &p) {
      defer_rep = storeRepP(0) ;
    }
    virtual ~abstractStoreRepI() { }
    int get_alloc_id() const override ;
    void allocate(const entitySet &p) override ;
    store_type RepType() const override ;
    entitySet domain() const override ;
    void shift(int_type offset) override ;
    void set_elem_size(int sz) override ;
    void setIsMat(bool im) override ;
    storeRep * new_store(const entitySet &p) const override ;
    storeRep * new_store(const entitySet &p, const int *cnt) const override ;
    storeRepP remap(const dMap &m) const override ;
    storeRepP freeze() override ;
    storeRepP thaw() override ;
    void copy(storeRepP &st, const entitySet &context) override ;
    void gather(const dMap &m, storeRepP &st, const entitySet &context) override ;
    void scatter(const dMap &m, storeRepP &st, const entitySet &context) override ;
    int pack_size(const entitySet &e, entitySet &packed) override ;
    int pack_size(const entitySet &e) override ;
    int estimated_pack_size(const entitySet &e) override ;
    void pack(void *ptr, int &loc, int &size, const entitySet &e) override ;
    void unpack(void *ptr, int &loc, int &size, const sequence &seq) override ;

    std::ostream & Print(std::ostream &s) const override ;
    std::istream & Input(std::istream &s) override ;
    void readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char *name, frame_info &fi, entitySet &en) override ;
    void writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char *name, entitySet &en) const override ;
#ifdef H5_HAVE_PARALLEL
    void readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en, hid_t xfer_plist_id) override ;
    void writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet& en, hid_t xfer_plist_id) const override ;
#endif
    DatatypeP getType() override ;
    frame_info get_frame_info() override ;
    storeRepP getRep() override ;
    storeRepP getRep() const override ;
    int getDomainKeySpace() const override ;
    void setDomainKeySpace(int v) override ;
  } ;

  class abstractStore : public store_instance {
    typedef abstractStoreRepI storeType ;
    abstractStore(abstractStore const & src) {
      setRep(src.Rep()) ;
    }
    abstractStore & operator=(abstractStore const & src) {
      setRep(src.Rep()) ;
      return *this ;
    }
  public:
    abstractStore() {
      setRep(new storeType) ;
    }
    abstractStore(storeRepP rp) {
      setRep(rp) ;
    }
    virtual ~abstractStore() { }
    abstractStore & operator=(storeRepP sp) {
      setRep(sp) ;
      return *this ;
    }
    instance_type access() const override
      { return READ_WRITE ; }
    void notification() override { } ;
  } ;

  class const_abstractStore : public store_instance {
    typedef abstractStoreRepI storeType ;
    const_abstractStore(abstractStore const & src) {
      setRep(src.Rep());
    }
    const_abstractStore(const_abstractStore const & src) {
      setRep(src.Rep()) ;
    }
    const_abstractStore & operator=(abstractStore const & src) {
      setRep(src.Rep());
      return *this ;
    }
    const_abstractStore & operator=(const_abstractStore const & src) {
      setRep(src.Rep()) ;
      return *this ;
    }
  public:
    const_abstractStore() {
      setRep(new storeType) ;
    }
    const_abstractStore(storeRepP rp) {
      setRep(rp) ;
    }
    virtual ~const_abstractStore() { }
    instance_type access() const override
      { return READ_ONLY ; }
    void notification() override { } ;
  } ;

  /** ************************************************************************
   *
   * @brief cpypacksize() returns the 
   * function behaves better with valgrind than the MPI_Pack facilities
   *
   * @param [p] pointer to array to be packed
   * @param [num] number of elements in array to be packed
   * @returns size of packed data
   ** ************************************************************************/
  template <class T> inline size_t cpypacksize(T *p, int num) {
    return sizeof(T)*num ;
  }

  /** ************************************************************************
   *
   * @brief cpypack() is a replacement for MPI_Pack that uses memcpy.  This
   * function behaves better with valgrind than the MPI_Pack facilities
   *
   * @param [buf] input pointer where data will be packed
   * @param [position] input current location in buf
   * @param [outcount] size of input buffer (used for checking overflow)
   * @param [p] pointer to object ot be packed.
   * @param [num] number of elements in array to be packed
   *
   ** ************************************************************************/
  template <class T> inline void cpypack(void *buf, int &position, int outcount,
                                         T *p, int num) {
    std::memcpy((unsigned char *)buf+position,
                reinterpret_cast<void *>(p), sizeof(T)*num) ;
    position += sizeof(T)*num ;
    WARN(position>outcount) ;
  }
  
  /** ************************************************************************
   *
   * @brief cpyunpack() is a replacement for MPI_Unpack that uses memcpy.  
   * This function behaves better with valgrind than the MPI_Pack facilities
   *
   * @param [buf] input pointer where data will be extracted
   * @param [position] input current location in buf
   * @param [outcount] size of input buffer (used for checking overflow)
   * @param [p] pointer to object ot be extracted
   * @param [num] number of elements in array to be extracted
   *
   ** ************************************************************************/
  template <class T> inline void cpyunpack(void *buf, int &position, int incount,
                                           T *p, int num) {
    std::memcpy(reinterpret_cast<void *>(p),
                (unsigned char *)buf+position, sizeof(T)*num) ;
    position += sizeof(T)*num ;
    WARN(position>incount) ;
  }

  /** ************************************************************************
   *
   * @brief scratchBuffer is a contiguous array of T used for temporary
   * storage when container data is passed to memcpy, MPI, or HDF5.
   * std::vector<bool> is a packed bit container that cannot provide a
   * contiguous bool array, so container data must not be staged in a
   * std::vector<T>.  scratchBuffer provides the subset of the std::vector
   * interface used by the container I/O routines.
   *
   ** ************************************************************************/
  template <class T> class scratchBuffer {
    std::unique_ptr<T[]> buf ;
    size_t sz ;
  public:
    typedef T value_type ;
    scratchBuffer() : sz(0) {}
    explicit scratchBuffer(size_t n) : buf(n>0?new T[n]():nullptr), sz(n) {}
    scratchBuffer(scratchBuffer &&) = default ;
    scratchBuffer &operator=(scratchBuffer &&) = default ;
    size_t size() const { return sz ; }
    bool empty() const { return sz == 0 ; }
    T *data() { return buf.get() ; }
    const T *data() const { return buf.get() ; }
    T &operator[](size_t i) { return buf[i] ; fatal(i >= sz) ; }
    const T &operator[](size_t i) const { return buf[i] ; fatal(i >= sz) ; }
    /// Resize the buffer, preserving existing values like std::vector
    void resize(size_t n) {
      if(n == sz)
        return ;
      std::unique_ptr<T[]> nbuf(n>0?new T[n]():nullptr) ;
      const size_t ncopy = std::min(n,sz) ;
      for(size_t i=0;i<ncopy;++i)
        nbuf[i] = buf[i] ;
      buf.swap(nbuf) ;
      sz = n ;
    }
    void swap(scratchBuffer &other) {
      buf.swap(other.buf) ;
      std::swap(sz,other.sz) ;
    }
  } ;

}

#endif

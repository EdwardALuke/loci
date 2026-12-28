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
#ifndef GPUBLACKBOX_H
#define GPUBLACKBOX_H

#include <Config/conf.h>

#include <mpi.h>

#include <Tools/debug.h>
#include <store_rep.h>
#include <istream>
#include <ostream>
#include <data_traits.h>

namespace Loci {
  template<typename T>
  class gpublackboxRepI : public gpuRep {
    entitySet store_domain ;
    T *attrib_data ;

  public:
    gpublackboxRepI() { attrib_data = 0 ; store_domain = interval(UNIVERSE_MIN,UNIVERSE_MAX) ; }
    gpublackboxRepI(const entitySet &p) { attrib_data = 0 ; store_domain = p ; }
    virtual ~gpublackboxRepI() ;
    virtual void allocate(const entitySet & p) ;
    virtual void shift(int_type offset) ;
    virtual store_type RepType() const ;
    virtual entitySet domain() const ;
    virtual storeRep * new_store(const entitySet & p) const ;
    virtual storeRep * new_store(const entitySet & p, const int * cnt) const ;
    virtual storeRepP remap(const dMap & m) const ;
    virtual storeRepP freeze() ;
    virtual storeRepP thaw() ;
    virtual void copy(storeRepP &st, const entitySet &context);
    virtual void gather(const dMap &m, storeRepP &st,
                        const entitySet &context) ;
    virtual void scatter(const dMap &m, storeRepP &st,
                         const entitySet &context) ;
    virtual int pack_size(const entitySet &e, entitySet &packed) ;
    virtual int pack_size(const entitySet &e) ;
    virtual int estimated_pack_size(const entitySet &e) ;

    virtual void pack(void *ptr, int &loc, int &size, const entitySet &e) ;
    virtual void unpack(void *ptr, int &loc, int &size, const sequence &seq) ;

    virtual std::ostream &Print(std::ostream &s) const;
    virtual std::istream &Input(std::istream &s);
    virtual void readhdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en) ;
    virtual void writehdf5(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet& en) const ;
#ifdef H5_HAVE_PARALLEL
    virtual void readhdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, frame_info &fi, entitySet &en, hid_t xfer_plist_id) ;
    virtual void writehdf5P(hid_t group_id, hid_t dataspace, hid_t dataset, hsize_t dimension, const char* name, entitySet& en, hid_t xfer_plist_id) const ;
#endif
    virtual DatatypeP getType() ;
    virtual frame_info get_frame_info() ;
    T *get_blackbox() { return attrib_data; }
    virtual void copyFrom(const storeRepP &p, entitySet set) ;
    virtual void copyTo(storeRepP & p, entitySet set) const ;
  } ;

  template<typename T>
  gpublackboxRepI<T>::~gpublackboxRepI() {
    if(attrib_data != 0)
      delete attrib_data ;
  }

  template<typename T>
  void gpublackboxRepI<T>::allocate(const entitySet &p) {
    if(p == EMPTY) {
      // return instead of releasing memory
      return ;
      //if(attrib_data != 0) {
      //  delete attrib_data ;
      //  attrib_data = 0 ;
      //}
      //attrib_data = new T ;
    } else {
      if(attrib_data == 0)
        attrib_data = new T ;
    }
    store_domain = p;
    dispatch_notify();
  }

  template<typename T>
  storeRep * gpublackboxRepI<T>::new_store(const entitySet &p) const {
    return new gpublackboxRepI<T>(p);
  }

  template<typename T>
  storeRep * gpublackboxRepI<T>::new_store(const entitySet &p, const int* cnt) const {
    storeRep* sp = 0;
    cerr << " This method should not be called for a dMap " << endl ;
    return sp ;
  }

  template<typename T>
  store_type gpublackboxRepI<T>::RepType() const {
    return GPUBLACKBOX;
  }

  template<typename T>
  entitySet gpublackboxRepI<T>::domain() const {
    return store_domain;
  }

  template<typename T>
  void gpublackboxRepI<T>::shift(int_type offset) {
    cerr << "shift not supported in GPUBLACKBOX!" << endl ;
  }

  template<typename T>
  std::ostream & gpublackboxRepI<T>::Print(std::ostream &s) const {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    s << '{' << domain() << std::endl;
    s << '}' << std::endl;
    return s;
  }

  template<typename T>
  std::istream & gpublackboxRepI<T>::Input(std::istream &s) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    return s;
  }

  template<typename T>
  void gpublackboxRepI<T>::readhdf5(hid_t group_id,
                                    hid_t dataspace,
                                    hid_t dataset,
                                    hsize_t dimension,
                                    const char* name,
                                    frame_info &fi, entitySet &en) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  void gpublackboxRepI<T>::writehdf5(hid_t group_id,
                                     hid_t dataspace,
                                     hid_t dataset,
                                     hsize_t dimension,
                                     const char* name,
                                     entitySet& en) const {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

#ifdef H5_HAVE_PARALLEL
  template<typename T>
  void gpublackboxRepI<T>::readhdf5P(hid_t group_id,
                                     hid_t dataspace,
                                     hid_t dataset,
                                     hsize_t dimension,
                                     const char* name,
                                     frame_info &fi,
                                     entitySet &en,
                                     hid_t xfer_plist_id) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  void gpublackboxRepI<T>::writehdf5P(hid_t group_id,
                                      hid_t dataspace,
                                      hid_t dataset,
                                      hsize_t dimension,
                                      const char* name,
                                      entitySet& en,
                                      hid_t xfer_plist_id) const {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }
#endif

  template<typename T>
  DatatypeP gpublackboxRepI<T>::getType() {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    return 0 ;
  }

  template<typename T> 
  frame_info gpublackboxRepI<T>::get_frame_info() {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    frame_info fi ;
    return fi ;
  }

  template<typename T>
  void gpublackboxRepI<T>::copyFrom(const storeRepP &p, entitySet set) {
    if(p->RepType() == Loci::BLACKBOX) {
      blackbox<T> src(p) ;
      *attrib_data = *src ;
    } else {
      cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl ;
      Loci::Abort() ;
    }
  }

  template<typename T>
  void gpublackboxRepI<T>::copyTo(storeRepP & p, entitySet set) const {
    if(p->RepType() == Loci::BLACKBOX) {
      blackbox<T> dst(p) ;
      *dst = *attrib_data ;
    } else {
      cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl ;
      Loci::Abort() ;
    }
  }

  template<typename T>
  class gpublackbox : public store_instance {
    typedef gpublackboxRepI<T> blackboxType;
    T * data;
    gpublackbox(const gpublackbox &var) { setRep(var.Rep()); }
    gpublackbox & operator=(const gpublackbox &p) {setRep(p.Rep()); return *this; }
  public:
    typedef T containerType;
    gpublackbox() { setRep(new blackboxType); }

    gpublackbox(storeRepP rp) { setRep(rp); }

    virtual ~gpublackbox();


    gpublackbox & operator=(storeRepP p) {setRep(p); return *this; }
    gpublackbox & operator=(const T &v) { *data = v; return *this; }

    virtual void notification();

    T * operator->() { return data; }
    const T * operator->() const { return data; }

    T &operator*() { return *data; }
    const T &operator*() const { return *data; }

    T &operator[](int indx) {
#ifdef BOUNDS_CHECK
      fatal(data == NULL);
      fatal(!Rep()->domain().inSet(indx));
#endif
      return *data;
    }

    const T &operator[](int indx) const {
#ifdef BOUNDS_CHECK
      fatal(data == NULL);
      fatal(!Rep()->domain().inSet(indx));
#endif
      return *data;
    }

    void set_entitySet(const entitySet &ptn) {Rep()->allocate(ptn); }

    entitySet domain() const { return Rep()->domain(); }

    std::ostream &Print(std::ostream &s) const { return Rep()->Print(s); }
    std::istream &Input(std::istream &s) { return Rep()->Input(s); }
  };

  template<typename T>
  gpublackbox<T>::~gpublackbox() {}

  template<typename T> 
  void gpublackbox<T>::notification() {
    data = 0 ;
    NPTR<blackboxType> p(Rep());
    if(p!=0)
      data = p->get_blackbox();
    warn(p==0);
  }

  template<typename T> 
  inline std::ostream & operator<<(std::ostream &s, const gpublackbox<T> &t)
  {
    return t.Print(s);
  }

  template<typename T> 
  inline std::istream & operator>>(std::istream &s, gpublackbox<T> &t)
  {
    return t.Input(s);
  }

  template<typename T> 
  class const_gpublackbox : public store_instance {
    typedef T containerType;
    typedef gpublackboxRepI<T> blackboxType;
    const T * data;
    const_gpublackbox(const const_gpublackbox<T> &var) { setRep(var.Rep()); }
    const_gpublackbox(const gpublackbox<T> &var) { setRep(var.Rep()); }
    const_gpublackbox & operator=(const const_gpublackbox<T> &p)
      { setRep(p.Rep()); return *this;}
    const_gpublackbox & operator=(const gpublackbox<T> &p)
      { setRep(p.Rep()); return *this;}
  public:
    const_gpublackbox() { setRep(new blackboxType); }
    const_gpublackbox(storeRepP rp) { setRep(rp); }

    virtual ~const_gpublackbox();

    const_gpublackbox & operator=(storeRepP p)
    { setRep(p); return *this;}

    virtual void notification();
    virtual instance_type access() const;

    const T * operator->() const { return data; }

    const T &operator*() const { return *data; }

    const T &operator[](int indx) const {
#ifdef BOUNDS_CHECK
      fatal(data == NULL);
      fatal(!Rep()->domain().inSet(indx));
#endif
      return *data;
    }

    entitySet domain() const { return Rep()->domain(); }

    std::ostream &Print(std::ostream &s) const { return Rep()->Print(s); }
  };

  template<typename T>
  const_gpublackbox<T>::~const_gpublackbox() {}

  template<typename T>
  void const_gpublackbox<T>::notification() {
    NPTR<blackboxType> p(Rep());
    if(p!=0) data = p->get_blackbox();
    warn(p==0);
  }

  template<typename T>
  storeRepP gpublackboxRepI<T>::remap(const dMap &m) const {
    gpublackbox<T> r;
    r.set_entitySet(m.image(m.domain()&domain()));
    if(attrib_data!=0)
      *r = *attrib_data;
    return r.Rep();
  }

  template<typename T>
  storeRepP gpublackboxRepI<T>::freeze() {
    return getRep() ;
  }

  template<typename T>
  storeRepP gpublackboxRepI<T>::thaw() {
    return getRep() ;
  }

  template<typename T>
  void gpublackboxRepI<T>::copy(storeRepP &st, const entitySet &context) {
    warn((store_domain - context) != EMPTY);
    blackbox<T> p(st);
    allocate(context) ;
    if(attrib_data != 0)
      *attrib_data = *p ;
    dispatch_notify();
  }

  template<typename T>
  void gpublackboxRepI<T>::gather(const dMap &m, storeRepP &st,
                                  const entitySet &context) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  void gpublackboxRepI<T>::scatter(const dMap &m, storeRepP &st,
                                   const entitySet &context) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  int gpublackboxRepI<T>::pack_size(const entitySet &eset) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    return 0;
  }

  template<typename T>
  int gpublackboxRepI<T>::estimated_pack_size(const entitySet &eset) {
    return 0;
  }

  template<typename T>
  int gpublackboxRepI<T>::pack_size(const entitySet &e, entitySet& packed) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
    return 0;
  }

  template<typename T>
  void gpublackboxRepI<T>::pack(void *ptr, int &loc, int &size,
                                const entitySet &e) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  void gpublackboxRepI<T>::unpack(void *ptr, int &loc, int &size,
                                  const sequence &seq) {
    cerr << "GPUBLACKBOX " << __FILE__ << "(" << __LINE__ << ")" << endl;
  }

  template<typename T>
  store_instance::instance_type const_gpublackbox<T>::access() const {
    return READ_ONLY;
  }

  template<typename T> 
  inline std::ostream & operator<<(std::ostream &s,
                                   const const_gpublackbox<T> &t) {
    return t.Print(s);
  }
} // end: namespace Loci

#endif

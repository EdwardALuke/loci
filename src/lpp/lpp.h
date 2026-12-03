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
#ifndef LPP_H
#define LPP_H

#include "Tools/variable.h"
#include "template_engine.h"
#include <list>
#include <string>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <map>

extern bool prettyOutput ;

extern Loci::variable convertVariable(Loci::variable v) ;

struct parseError {
  std::string error_type ;
  parseError(std::string errs) : error_type(errs) {}
} ;

struct parseSharedInfo {
  std::set<std::string> includedFiles ;
  std::vector<std::string> fileNameStack ;
  std::vector<std::string> dependFileList ;
  bool no_cuda ;
  bool test_parse ;
  int diag_level ;
  int debug_info ;
  parseSharedInfo() { no_cuda = true ; test_parse= false;  diag_level = 0 ;
    debug_info = 0 ;}
  
} ;

struct parseRuleLineInfo {
  int rule_type ;
  int signature ;
  int applyop ;
  int constraint ;
  int parametric ;
  int conditional ;
  int specialized ;
  std::vector<int> options ;
  std::vector<int> inplace ;
  std::vector<int> comments ;
  int prelude ;
  int compute ;
  void clear() ;
} ;

struct parseRuleInfo {
  int is_gpu ;
  std::string rule_type ;
  std::string signature ;
  std::string applyop ;
  std::string constraint ;
  std::string parametric ;
  std::string conditional ;
  int is_specialized ;
  std::vector<std::string> options ;
  std::vector<std::string> inplace ;
  std::vector<std::string> comments ;
  int use_prelude ;
  std::string prelude ;
  int use_compute ;
  std::string compute ;
  std::string template_name ;
  parseRuleLineInfo lines ;
  Loci::DictionaryTemplateValue ctx ;
  void clear() ;
} ;

class parseFile {
  int rule_cnt ;
  std::string filename ;
  int line_no ;
  std::ifstream is ;
  std::string docvarname ;

  struct typedoc {
    std::string container ;
    std::string container_args ;
    std::string filename ;
    std::string comment ;
    int lineno ;
    Loci::variable v ;
    std::string getFileLoc() const {
      std::ostringstream buf ;
      buf << filename << ':' << lineno ;
      return buf.str() ;
    }

    typedoc() { lineno = -1 ; }
  } ;
  std::map<Loci::variable,typedoc> type_map ;
  std::vector<typedoc> access_types ;
  std::map<std::string,int> access_map ;

  Loci::TemplateEngine cuda_templates ;
  Loci::TemplateEngine cpu_templates ;

  std::string uniqueClassName() {
    std::string class_name = "file_" ;
    for(size_t i=0;i<filename.size();++i) {
      char c = filename[i] ;
      if(isalpha(c) || isdigit(c) || c=='_')
        class_name += c ;
      if(c == '.')
        break ;
    }
    class_name += '0' + (rule_cnt/100)%10 ;
    class_name += '0' + (rule_cnt/10)%10 ;
    class_name += '0' + (rule_cnt)%10 ;
    rule_cnt++ ;
    timespec tdata ;
    clock_gettime(CLOCK_MONOTONIC,&tdata) ;
    
    std::ostringstream tss ;
    tss << '_' << tdata.tv_sec << 'm' << tdata.tv_nsec/1000000 ;
    
    class_name += tss.str() ;

    return class_name ;
  }
  
  void addAccess(const typedoc &doc) {
    std::string key = doc.getFileLoc() ;
    if(access_map.find(key) == access_map.end()) {
      int id = access_types.size() ;
      access_types.push_back(doc) ;
      access_map[key] = id ;
    }
  }
  
  bool checkTypeValid(std::map<Loci::variable,typedoc>::const_iterator mi) {
    return(mi != type_map.end()) ;
  }
  std::map<Loci::variable,typedoc>::const_iterator
  lookupVarType(Loci::variable v) {
    v = convertVariable(v) ;
    auto mi  = type_map.find(v) ;
    if(!checkTypeValid(mi)) {
      v = v.new_offset(0) ;
      v = v.drop_assign() ;
      while(v.time() != Loci::time_ident())
        v = v.parent() ;

      mi = type_map.find(v) ;
      if(!checkTypeValid(mi)) {
        while(v.get_info().namespac.size() != 0)
          v = v.drop_namespace() ;
        mi = type_map.find(v) ;
      }
    }
    if(checkTypeValid(mi))
      addAccess(mi->second) ;
    else if(v.is_time_variable()) {
      typedoc data ;
      data.container = "param" ;
      data.container_args = "<int>" ;
      data.v = v ;
      type_map[v] = data ;
      return lookupVarType(v) ;
    }
    return mi ;
  }
  int killsp() ;
  std::string killspout(std::ostream &outputFile) ;

  void syncFile(std::ostream &outputFile) {
    if(!prettyOutput)
      outputFile << "#line " << line_no << " \"" << filename << "\"" << std::endl ;
  }

  void validate_VariableAccess(Loci::variable v, 
			       const std::list<Loci::variable> &vlist,
			       bool first_name,
			       const std::map<Loci::variable,std::string> &vnames,
			       const std::set<std::list<Loci::variable> > &validate_set) ;

  std::string process_String(std::string instring,
			     const std::map<Loci::variable,std::string> &vnames,
			     const std::set<std::list<Loci::variable> > &validate_set) ;
  
  void process_SpecialCommand(std::ostream &outputFile,
                              const std::map<Loci::variable,std::string> &vnames,
                              int &openbrace) ;
  void process_Prelude(std::ostream &outputFile,
                       const std::map<Loci::variable,std::string> &vnames) ;
  void process_Compute(std::ostream &outputFile,
                       const std::map<Loci::variable,std::string> &vnames) ;
  void process_Calculate(std::ostream &outputFile,
                         const std::map<Loci::variable,std::string> &vnames,
                         const std::set<std::list<Loci::variable> > & validate_set) ;
  void process_Calculate2(std::ostream &outputFile,
                          const std::map<Loci::variable,std::string> &vnames,
                          const std::set<std::list<Loci::variable> > & validate_set,
                          const parseSharedInfo &parseInfo) ;

  void setup_Type(std::ostream &outputFile, const std::string &comment) ;
  void setup_Untype(std::ostream &outputFile) ;
  void setup_Rule(std::ostream &outputFile,const std::string &comment,
                  const parseSharedInfo &parseInfo) ;
  void setup_cudaRule(std::ostream &outputFile,const std::string &comment,
                      const parseSharedInfo &parseInfo) ;

  void skip_lpp_conditional(std::ostream &outputFile) ;
  void setup_Test(std::ostream &outputFile) ;

  void parse_rule_info(
    bool is_gpu,
    parseSharedInfo const & parseInfo,
    parseRuleInfo & ruleInfo
  ) ;

  void process_and_validate_rule_info(
    std::string const & comment, std::string const & docvarname,
    parseSharedInfo const & parseInfo,
    parseRuleInfo & ruleInfo
  ) ;

  void render_rule(
    std::ostream & os, parseSharedInfo const & parseInfo,
    parseRuleInfo const & ruleInfo
  ) ;

public:
  parseFile() {
    line_no = 0 ;
    rule_cnt = 0 ;
    Loci::variable OUTPUT("OUTPUT") ;
    typedoc data ;
    data.container = "param" ;
    data.container_args = "<bool>" ;
    data.v = OUTPUT ;
    data.filename = "SYSTEM" ;
    data.lineno = 1 ;
    
    type_map[OUTPUT] = data ;
    Loci::variable EMPTY("EMPTY") ;
    data.container = "Constraint" ;
    data.container_args = "" ;
    data.v = EMPTY ;
    data.lineno = 2 ;
    type_map[EMPTY] = data ;
    Loci::variable UNIVERSE("UNIVERSE") ;
    data.v = UNIVERSE ;
    data.lineno = 3 ;
    type_map[UNIVERSE] = data ;
  }
  void initialize() ;
  void processFile(std::string file, std::ostream &outputFile,
		   parseSharedInfo &parseInfo,int level = 0) ;
} ;

extern std::list<std::string> include_dirs ;

void setSystemVar(const std::string &var, const std::string &val) ;
bool checkSystemVar(const std::string &var) ;
std::string getSystemVar(const std::string &var) ;
void evalSystemVars(std::map<std::string,int> &varmap) ;


#endif

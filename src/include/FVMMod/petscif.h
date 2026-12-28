#ifndef LOCI_PETSCIF_H
#define LOCI_PETSCIF_H

#include <petsc.h>
#include <petscerror.h>
#include <petscksp.h>

#include <Loci>

#include <ostream>

#if (PETSC_VERSION_MAJOR > 3) || ((PETSC_VERSION_MAJOR == 3) && (PETSC_VERSION_MINOR > 1))
#define PETSC_32_API
#endif

#if ((PETSC_VERSION_MAJOR > 3) || (PETSC_VERSION_MAJOR == 3) && (PETSC_VERSION_MINOR > 2))
#define PETSC_33_API
#endif

#if ((PETSC_VERSION_MAJOR > 3) || (PETSC_VERSION_MAJOR == 3) && (PETSC_VERSION_MINOR > 4))
#define PETSC_35_API
#endif

#if PETSC_VERSION_GE(3,15,0)
#define LociPetscCall(expr) PetscCall(expr)
#else
#define LociPetscCall(expr) do { PetscErrorCode _ierr = (expr); CHKERRQ(_ierr); } while (0)
#endif

#ifndef PETSC_CURRENT
#define PETSC_CURRENT PETSC_DEFAULT
#endif

enum PetscMatrixType {
  PETSC_MATRIX_TYPE_SEQ_SCALAR,
  PETSC_MATRIX_TYPE_SEQ_BLOCKED,
  PETSC_MATRIX_TYPE_PAR_SCALAR,
  PETSC_MATRIX_TYPE_PAR_BLOCKED,
  PETSC_MATRIX_TYPE_UNKNOWN
};

class PetscSeqScalarMatrixTypes {
public:
  static constexpr char const * Types[] = {
    MATSEQAIJ, MATSEQAIJCUSPARSE, MATSEQAIJHIPSPARSE,
    MATSEQAIJKOKKOS, MATSEQAIJVIENNACL, MATSEQAIJSELL,
    MATSEQAIJMKL
  };

  static constexpr size_t N = sizeof(Types)/sizeof(Types[0]);

  static bool contains(MatType mat_type) {
    for(size_t i = 0; i < N; ++i) {
      if(strcmp(Types[i], mat_type) == 0) {
        return true;
      }
    }
    return false;
  }
};

inline
std::ostream & operator<<(std::ostream & s, PetscSeqScalarMatrixTypes const & obj) {
  s << PetscSeqScalarMatrixTypes::Types[0];
  for(size_t i = 1; i < PetscSeqScalarMatrixTypes::N; ++i) {
    s << ',' << PetscSeqScalarMatrixTypes::Types[i];
  }
  return s;
}

class PetscSeqBlockedMatrixTypes {
public:
  static constexpr char const * Types[] = {
    MATSEQBAIJ, MATSEQBAIJMKL
  };

  static constexpr size_t N = sizeof(Types)/sizeof(Types[0]);

  static bool contains(MatType mat_type) {
    for(size_t i = 0; i < N; ++i) {
      if(strcmp(Types[i], mat_type) == 0) {
        return true;
      }
    }
    return false;
  }
};

inline
std::ostream & operator<<(std::ostream & s, PetscSeqBlockedMatrixTypes const & obj) {
  s << PetscSeqBlockedMatrixTypes::Types[0];
  for(size_t i = 1; i < PetscSeqBlockedMatrixTypes::N; ++i) {
    s << ',' << PetscSeqBlockedMatrixTypes::Types[i];
  }
  return s;
}

class PetscParScalarMatrixTypes {
public:
  static constexpr char const * Types[] = {
    MATMPIAIJ, MATMPIAIJCUSPARSE, MATMPIAIJHIPSPARSE,
    MATMPIAIJKOKKOS, MATMPIAIJVIENNACL, MATMPIAIJSELL,
    MATMPIAIJMKL
  };

  static constexpr size_t N = sizeof(Types)/sizeof(Types[0]);

  static bool contains(MatType mat_type) {
    for(size_t i = 0; i < N; ++i) {
      if(strcmp(Types[i], mat_type) == 0) {
        return true;
      }
    }
    return false;
  }
};

inline
std::ostream & operator<<(std::ostream & s, PetscParScalarMatrixTypes const & obj) {
  s << PetscParScalarMatrixTypes::Types[0];
  for(size_t i = 1; i < PetscParScalarMatrixTypes::N; ++i) {
    s << ',' << PetscParScalarMatrixTypes::Types[i];
  }
  return s;
}

class PetscParBlockedMatrixTypes {
public:
  static constexpr char const * Types[] = {
    MATMPIBAIJ, MATMPIBAIJMKL
  };

  static constexpr size_t N = sizeof(Types)/sizeof(Types[0]);

  static bool contains(MatType mat_type) {
    for(size_t i = 0; i < N; ++i) {
      if(strcmp(Types[i], mat_type) == 0) {
        return true;
      }
    }
    return false;
  }
};

inline
std::ostream & operator<<(std::ostream & s, PetscParBlockedMatrixTypes const & obj) {
  s << PetscParBlockedMatrixTypes::Types[0];
  for(size_t i = 1; i < PetscParBlockedMatrixTypes::N; ++i) {
    s << ',' << PetscParBlockedMatrixTypes::Types[i];
  }
  return s;
}

inline
PetscMatrixType PetscGetMatrixType(MatType mat_type) {
  PetscMatrixType mtype = PETSC_MATRIX_TYPE_UNKNOWN;
  if(PetscSeqScalarMatrixTypes::contains(mat_type)) {
    mtype = PETSC_MATRIX_TYPE_SEQ_SCALAR;
  }
  if(PetscSeqBlockedMatrixTypes::contains(mat_type)) {
    mtype = PETSC_MATRIX_TYPE_SEQ_BLOCKED;
  }
  if(PetscParScalarMatrixTypes::contains(mat_type)) {
    mtype = PETSC_MATRIX_TYPE_PAR_SCALAR;
  }
  if(PetscParBlockedMatrixTypes::contains(mat_type)) {
    mtype = PETSC_MATRIX_TYPE_PAR_BLOCKED;
  }
  return mtype;
}

// Create a namespace for the PETSC objects so there is no confusion. Note that
// there is already a type "Mat" defined by Loci.
namespace Petsc {
  typedef struct _p_Vec* Vec;
  typedef struct _p_Mat* Mat;
  typedef struct _p_KSP* KSP;
}

namespace Loci {

  typedef double real;

  //-----------------------------------------------------------------------------
  // Wrapper classes for PETSC objects. These have been created primarily to
  // handle memory management.

  class PetscScalarVector {
  private:
    bool created;
    mutable Petsc::Vec v;

  public:
    PetscScalarVector() : created(false) {}

    ~PetscScalarVector() {
      if(created) {
#ifdef PETSC_32_API
        VecDestroy(&v);
#else
        VecDestroy(v);
#endif
      }
    }

    int Clear() {
      if(created) {
#ifdef PETSC_32_API
        LociPetscCall(VecDestroy(&v));
#else
        LociPetscCall(VecDestroy(v));
#endif
        created = false;
      }
      return 0;
    }

    int AssemblyBegin() const {
      LociPetscCall(VecAssemblyBegin(v));
      return 0;
    }

    int AssemblyEnd() const {
      LociPetscCall(VecAssemblyEnd(v));
      return 0;
    }

    int CreateCOO(
                  PetscInt const n, PetscInt const N,
                  PetscCount const ncoo, PetscInt const * coo_i,
                  char const * system_name,
                  char const * options_prefix
                  ) {
      if(created) return 0;

      LociPetscCall(VecCreate(MPI_COMM_WORLD, &v));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(VecSetType(v, VECMPI));
      } else {
        LociPetscCall(VecSetType(v, VECSEQ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)v, options_prefix));
      LociPetscCall(VecSetFromOptions(v));
      VecType vec_type;
      LociPetscCall(VecGetType(v, &vec_type));
      if(vec_type != nullptr) {
        if(Loci::MPI_processes > 1) {
          if(strncmp(vec_type, VECSEQ, strlen(VECSEQ)) == 0) {
            if(Loci::MPI_rank == 0) {
              std::cerr << "PETSc parallel vector type is required for system '"
                        << system_name << "," << std::endl;
            }
            Loci::Abort();
          }
        }
      }
      LociPetscCall(VecSetSizes(v, n, N));
      LociPetscCall(VecSetPreallocationCOO(v, ncoo, coo_i));

      created = true;
      return 0;
    }

    int Create(
               PetscInt n, PetscInt N,
               char const * system_name,
               char const * options_prefix
               ) {
      if(created) return 0;

      LociPetscCall(VecCreate(MPI_COMM_WORLD, &v));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(VecSetType(v, VECMPI));
      } else {
        LociPetscCall(VecSetType(v, VECSEQ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)v, options_prefix));
      LociPetscCall(VecSetFromOptions(v));
      VecType vec_type;
      LociPetscCall(VecGetType(v, &vec_type));
      if(vec_type != nullptr) {
        if(Loci::MPI_processes > 1) {
          if(strncmp(vec_type, VECSEQ, strlen(VECSEQ)) == 0) {
            if(Loci::MPI_rank == 0) {
              std::cerr << "PETSc parallel vector type is required for system '"
                        << system_name << "," << std::endl;
            }
            Loci::Abort();
          }
        }
      }
      LociPetscCall(VecSetSizes(v, n, N));
      LociPetscCall(VecSetUp(v));

      created = true;
      return 0;
    }

    Petsc::Vec const & Data() const { return v; }

    int GetArray(PetscScalar ** array) const {
      LociPetscCall(VecGetArray(v, array));
      return 0;
    }

    int GetOwnershipRange(PetscInt * low, PetscInt * high) const {
      LociPetscCall(VecGetOwnershipRange(v, low, high));
      return 0;
    }

    int RestoreArray(PetscScalar ** array) const {
      LociPetscCall(VecRestoreArray(v, array));
      return 0;
    }

    int SetValue(PetscInt const index, PetscScalar const * value) const {
      LociPetscCall(VecSetValues(v, 1, &index, value, INSERT_VALUES));
      return 0;
    }

    int SetValue(PetscScalar value) {
      LociPetscCall(VecSet(v, value));
      return 0;
    }

    int SetValuesCOO(PetscScalar const * values) {
      LociPetscCall(VecSetValuesCOO(v, values, INSERT_VALUES));
      return 0;
    }

    int Print(char const * filename) const {
      PetscViewer viewer;
      LociPetscCall(PetscViewerASCIIOpen(MPI_COMM_WORLD, filename, &viewer));
      LociPetscCall(VecView(v, viewer));
      LociPetscCall(PetscViewerDestroy(&viewer));
      return 0;
    }
  };

  class PetscBlockedVector {
  private:
    bool created;
    mutable Petsc::Vec v;

  public:
    PetscBlockedVector() : created(false) {}

    ~PetscBlockedVector() {
      if(created) {
#ifdef PETSC_32_API
        VecDestroy(&v);
#else
        VecDestroy(v);
#endif
      }
    }

    int Clear() {
      if(created) {
#ifdef PETSC_32_API
        LociPetscCall(VecDestroy(&v));
#else
        LociPetscCall(VecDestroy(v));
#endif
        created = false;
      }
      return 0;
    }

    int AssemblyBegin() const {
      LociPetscCall(VecAssemblyBegin(v));
      return 0;
    }

    int AssemblyEnd() const {
      LociPetscCall(VecAssemblyEnd(v));
      return 0;
    }

    int CreateCOO(
                  PetscInt bsz, PetscInt n, PetscInt N,
                  PetscInt const ncoo, PetscInt const * coo_i,
                  char const * system_name,
                  char const * options_prefix
                  ) {
      if(created) return 0;

      LociPetscCall(VecCreate(MPI_COMM_WORLD, &v));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(VecSetType(v, VECMPI));
      } else {
        LociPetscCall(VecSetType(v, VECSEQ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)v, options_prefix));
      LociPetscCall(VecSetFromOptions(v));
      VecType vec_type;
      LociPetscCall(VecGetType(v, &vec_type));
      if(vec_type != nullptr) {
        if(Loci::MPI_processes > 1) {
          if(strncmp(vec_type, VECSEQ, strlen(VECSEQ)) == 0) {
            if(Loci::MPI_rank == 0) {
              std::cerr << "PETSc parallel vector type is required for system '"
                        << system_name << "," << std::endl;
            }
            Loci::Abort();
          }
        }
      }
      LociPetscCall(VecSetSizes(v, n*bsz, N*bsz));
      LociPetscCall(VecSetBlockSize(v, bsz));
      LociPetscCall(VecSetPreallocationCOO(v, ncoo, coo_i));

      created = true;
      return 0;
    }

    int Create(
               PetscInt bsz, PetscInt n, PetscInt N,
               char const * system_name,
               char const * options_prefix
               ) {
      if(created) return 0;

      LociPetscCall(VecCreate(MPI_COMM_WORLD, &v));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(VecSetType(v, VECMPI));
      } else {
        LociPetscCall(VecSetType(v, VECSEQ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)v, options_prefix));
      LociPetscCall(VecSetFromOptions(v));
      VecType vec_type;
      LociPetscCall(VecGetType(v, &vec_type));
      if(vec_type != nullptr) {
        if(Loci::MPI_processes > 1) {
          if(strncmp(vec_type, VECSEQ, strlen(VECSEQ)) == 0) {
            if(Loci::MPI_rank == 0) {
              std::cerr << "PETSc parallel vector type is required for system '"
                        << system_name << "," << std::endl;
            }
            Loci::Abort();
          }
        }
      }
      LociPetscCall(VecSetSizes(v, n*bsz, N*bsz));
      LociPetscCall(VecSetBlockSize(v, bsz));
      LociPetscCall(VecSetUp(v));

      created = true;
      return 0;
    }

    Petsc::Vec const & Data() const { return v; }

    int GetArray(PetscScalar ** array) const {
      LociPetscCall(VecGetArray(v, array));
      return 0;
    }

    int GetOwnershipRange(PetscInt * low, PetscInt * high) const {
      LociPetscCall(VecGetOwnershipRange(v, low, high));
      return 0;
    }

    int RestoreArray(PetscScalar ** array) const {
      LociPetscCall(VecRestoreArray(v, array));
      return 0;
    }

    int SetValue(PetscInt const index, PetscScalar const * value) const {
      LociPetscCall(VecSetValuesBlocked(v, 1, &index, value, INSERT_VALUES));
      return 0;
    }

    int SetValue(PetscScalar value) {
      LociPetscCall(VecSet(v, value));
      return 0;
    }

    int SetValuesCOO(PetscScalar const * values) {
      LociPetscCall(VecSetValuesCOO(v, values, INSERT_VALUES));
      return 0;
    }

    int Print(char const * filename) const {
      PetscViewer viewer;
      LociPetscCall(PetscViewerASCIIOpen(MPI_COMM_WORLD, filename, &viewer));
      LociPetscCall(VecView(v, viewer));
      LociPetscCall(PetscViewerDestroy(&viewer));
      return 0;
    }
  };

  class PetscScalarMatrix {
  private:
    bool created;
    mutable Petsc::Mat m;
    PetscMatrixType mtype;

  public:
    PetscScalarMatrix() : created(false) {}

    ~PetscScalarMatrix() {
      if(created) {
#ifdef PETSC_32_API
        MatDestroy(&m);
#else
        MatDestroy(m);
#endif
      }
    }

    int Clear() {
      if(created) {
#ifdef PETSC_32_API
        LociPetscCall(MatDestroy(&m));
#else
        LociPetscCall(MatDestroy(m));
#endif
        created = false;
      }
      return 0;
    }

    int AssemblyBegin() const {
      LociPetscCall(MatAssemblyBegin(m, MAT_FINAL_ASSEMBLY));
      return 0;
    }

    int AssemblyEnd() const {
      LociPetscCall(MatAssemblyEnd(m, MAT_FINAL_ASSEMBLY));
      return 0;
    }

    int CreateCOO(
                  PetscInt const n, PetscInt const N,
                  PetscCount const ncoo, PetscInt * coo_i, PetscInt * coo_j,
                  char const * system_name, char const * options_prefix
                  ) {
      if(created) return 0;

      LociPetscCall(MatCreate(MPI_COMM_WORLD, &m));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(MatSetType(m, MATMPIAIJ));
      } else {
        LociPetscCall(MatSetType(m, MATSEQAIJ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)m, options_prefix));
      LociPetscCall(MatSetFromOptions(m));
      MatType mat_type;
      LociPetscCall(MatGetType(m, &mat_type));
      mtype = PetscGetMatrixType(mat_type);
      if(Loci::MPI_processes > 1) {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_PAR_SCALAR:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscParScalarMatrixTypes()
                      << std::endl;
          }
          Loci::Abort();
          break;
        }
      } else {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_SEQ_SCALAR:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscSeqScalarMatrixTypes()
                      << std::endl;
          }
          Loci::Abort();
          break;
        }
      }
      LociPetscCall(MatSetSizes(m, n, n, N, N));
      LociPetscCall(MatSetPreallocationCOO(m, ncoo, coo_i, coo_j));

      created = true;
      return 0;
    }

    int Create(
               PetscInt n, PetscInt N,
               PetscInt const * dnnz, PetscInt const * onnz,
               char const * system_name, char const * options_prefix
               ) {
      if(created) return 0;

      LociPetscCall(MatCreate(MPI_COMM_WORLD, &m));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(MatSetType(m, MATMPIAIJ));
      } else {
        LociPetscCall(MatSetType(m, MATSEQAIJ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)m, options_prefix));
      LociPetscCall(MatSetFromOptions(m));
      MatType mat_type;
      LociPetscCall(MatGetType(m, &mat_type));
      mtype = PetscGetMatrixType(mat_type);
      if(Loci::MPI_processes > 1) {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_PAR_SCALAR:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscParScalarMatrixTypes()
                      << std::endl;
          }
          Loci::Abort();
          break;
        }
      } else {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_SEQ_SCALAR:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscSeqScalarMatrixTypes()
                      << std::endl;
          }
          Loci::Abort();
          break;
        }
      }
      LociPetscCall(MatSetSizes(m, n, n, N, N));
      switch(mtype) {
      case PETSC_MATRIX_TYPE_PAR_SCALAR:
        LociPetscCall(MatMPIAIJSetPreallocation(m, 0, dnnz, 0, onnz));
        break;
      case PETSC_MATRIX_TYPE_SEQ_SCALAR:
        LociPetscCall(MatSeqAIJSetPreallocation(m, 0, dnnz));
        break;
      default:
        break;
      }
      LociPetscCall(MatSetUp(m));

      created = true;
      return 0;
    }

    Petsc::Mat const & Data() const { return m; }

    int GetOwnershipRange(PetscInt * firstRow, PetscInt * lastRow) {
      LociPetscCall(MatGetOwnershipRange(m, firstRow, lastRow));
      return 0;
    }

    int SetRowValues(
                     PetscInt const rowidx, PetscInt const ncols, PetscInt const * colidx,
                     PetscScalar const * colvals
                     ) const {
      LociPetscCall(MatSetValues(
                                 m, 1, &rowidx, ncols, colidx, colvals, INSERT_VALUES
                                 ));
      return 0;
    }

    int SetValuesCOO(PetscScalar const * values) {
      LociPetscCall(MatSetValuesCOO(m, values, INSERT_VALUES));
      return 0;
    }

    int Print(char const * filename) const {
      PetscViewer viewer;
      LociPetscCall(PetscViewerASCIIOpen(MPI_COMM_WORLD, filename, &viewer));
      LociPetscCall(MatView(m, viewer));
      LociPetscCall(PetscViewerDestroy(&viewer));
      return 0;
    }
  };

  class PetscBlockedMatrix {
  private:
    bool created;
    mutable Petsc::Mat m;
    PetscMatrixType mtype;

  public:
    PetscBlockedMatrix() : created(false) {}

    ~PetscBlockedMatrix() {
      if(created) {
#ifdef PETSC_32_API
        MatDestroy(&m);
#else
        MatDestroy(m);
#endif
      }
    }

    int Clear() {
      if(created) {
#ifdef PETSC_32_API
        LociPetscCall(MatDestroy(&m));
#else
        LociPetscCall(MatDestroy(m));
#endif
        created = false;
      }
      return 0;
    }

    int AssemblyBegin() const {
      LociPetscCall(MatAssemblyBegin(m, MAT_FINAL_ASSEMBLY));
      return 0;
    }

    int AssemblyEnd() const {
      LociPetscCall(MatAssemblyEnd(m, MAT_FINAL_ASSEMBLY));
      return 0;
    }

    int CreateCOO(
                  PetscInt bsz, PetscInt n, PetscInt N,
                  PetscInt const ncoo, PetscInt * coo_i, PetscInt * coo_j,
                  char const * system_name, char const * options_prefix
                  ) {
      if(created) return 0;

      LociPetscCall(MatCreate(MPI_COMM_WORLD, &m));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(MatSetType(m, MATMPIBAIJ));
      } else {
        LociPetscCall(MatSetType(m, MATSEQBAIJ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)m, options_prefix));
      LociPetscCall(MatSetFromOptions(m));
      MatType mat_type;
      LociPetscCall(MatGetType(m, &mat_type));
      mtype = PetscGetMatrixType(mat_type);
      if(Loci::MPI_processes > 1) {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_PAR_SCALAR:
        case PETSC_MATRIX_TYPE_PAR_BLOCKED:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscParScalarMatrixTypes()
                      << ", " << PetscParBlockedMatrixTypes() << std::endl;
          }
          Loci::Abort();
          break;
        }
      } else {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_SEQ_SCALAR:
        case PETSC_MATRIX_TYPE_SEQ_BLOCKED:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscSeqScalarMatrixTypes()
                      << ", " << PetscSeqBlockedMatrixTypes() << std::endl;
          }
          Loci::Abort();
          break;
        }
      }
      LociPetscCall(MatSetSizes(m, n*bsz, n*bsz, N*bsz, N*bsz));
      LociPetscCall(MatSetBlockSize(m, bsz));
      LociPetscCall(MatSetPreallocationCOO(m, ncoo, coo_i, coo_j));

      created = true;
      return 0;
    }

    int Create(
               PetscInt bsz, PetscInt n, PetscInt N,
               PetscInt const * dnnz, PetscInt const * onnz,
               char const * system_name, char const * options_prefix
               ) {
      if(created) return 0;

      LociPetscCall(MatCreate(MPI_COMM_WORLD, &m));
      if(Loci::MPI_processes > 1) {
        LociPetscCall(MatSetType(m, MATMPIBAIJ));
      } else {
        LociPetscCall(MatSetType(m, MATSEQBAIJ));
      }
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)m, options_prefix));
      LociPetscCall(MatSetFromOptions(m));
      MatType mat_type;
      LociPetscCall(MatGetType(m, &mat_type));
      mtype = PetscGetMatrixType(mat_type);
      if(Loci::MPI_processes > 1) {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_PAR_SCALAR:
        case PETSC_MATRIX_TYPE_PAR_BLOCKED:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscParScalarMatrixTypes()
                      << ", " << PetscParBlockedMatrixTypes() << std::endl;
          }
          Loci::Abort();
          break;
        }
      } else {
        switch(mtype) {
        case PETSC_MATRIX_TYPE_SEQ_SCALAR:
        case PETSC_MATRIX_TYPE_SEQ_BLOCKED:
          break;
        default:
          if(Loci::MPI_rank == 0) {
            std::cerr << "Supported matrix types for system '"
                      << system_name << "' are: " << PetscSeqScalarMatrixTypes()
                      << ", " << PetscSeqBlockedMatrixTypes() << std::endl;
          }
          Loci::Abort();
          break;
        }
      }
      vector<PetscInt> scalar_dnnz, scalar_onnz ;
      switch(mtype) {
      case PETSC_MATRIX_TYPE_PAR_SCALAR:
      case PETSC_MATRIX_TYPE_SEQ_SCALAR:
        scalar_dnnz.resize(n*bsz) ;
        scalar_onnz.resize(n*bsz) ;
        for(PetscInt i = 0; i < n; ++i) {
          for(PetscInt j = 0; j < bsz; ++j) {
            scalar_dnnz[i*bsz+j] = dnnz[i]*bsz ;
            scalar_onnz[i*bsz+j] = onnz[i]*bsz ;
          }
        }
        break ;
      default:
        // Bocked matrix types don't need these arrays.
        break ;
      }
      LociPetscCall(MatSetSizes(m, n*bsz, n*bsz, N*bsz, N*bsz));
      LociPetscCall(MatSetBlockSize(m, bsz));
      //switch(mtype) {
      //case PETSC_MATRIX_TYPE_PAR_BLOCKED:
      //case PETSC_MATRIX_TYPE_SEQ_BLOCKED:
      //  LociPetscCall(MatSetBlockSize(m, bsz));
      //  break;
      //default:
      //  break;
      //}
      switch(mtype) {
      case PETSC_MATRIX_TYPE_PAR_BLOCKED:
        LociPetscCall(MatMPIBAIJSetPreallocation(m, bsz, 0, dnnz, 0, onnz));
        break;
      case PETSC_MATRIX_TYPE_PAR_SCALAR:
        LociPetscCall(MatMPIAIJSetPreallocation(m, 0, &scalar_dnnz[0], 0, &scalar_onnz[0]));
        break;
      case PETSC_MATRIX_TYPE_SEQ_BLOCKED:
        LociPetscCall(MatSeqBAIJSetPreallocation(m, bsz, 0, dnnz));
        break;
      case PETSC_MATRIX_TYPE_SEQ_SCALAR:
        LociPetscCall(MatSeqAIJSetPreallocation(m, 0, &scalar_dnnz[0]));
        break;
      default:
        break;
      }
      LociPetscCall(MatSetUp(m));

      created = true;
      return 0;
    }

    bool isCreated() const {
      return created;
    }

    Petsc::Mat const & Data() const { return m; }

    int GetOwnershipRange(PetscInt * firstRow, PetscInt * lastRow) {
      LociPetscCall(MatGetOwnershipRange(m, firstRow, lastRow));
      return 0;
    }

    int SetRowValues(
                     PetscInt const bsz, PetscInt const rowidx, PetscInt const * rowsidx,
                     PetscInt const ncols, PetscInt const * colidx, PetscInt const * colsidx,
                     PetscScalar const * colvals
                     ) const {
      switch(mtype) {
      case PETSC_MATRIX_TYPE_SEQ_SCALAR:
      case PETSC_MATRIX_TYPE_PAR_SCALAR:
        LociPetscCall(MatSetValues(
                                   m, bsz, rowsidx, ncols*bsz, colsidx, colvals, INSERT_VALUES
                                   ));
        break;
      case PETSC_MATRIX_TYPE_SEQ_BLOCKED:
      case PETSC_MATRIX_TYPE_PAR_BLOCKED:
        LociPetscCall(MatSetValuesBlocked(
                                          m, 1, &rowidx, ncols, colidx, colvals, INSERT_VALUES
                                          ));
        break;
      default:
        break;
      }
      return 0;
    }

    int SetValuesCOO(PetscScalar const * values) {
      LociPetscCall(MatSetValuesCOO(m, values, INSERT_VALUES));
      return 0;
    }

    int Print(char const * filename) const {
      PetscViewer viewer;
      LociPetscCall(PetscViewerASCIIOpen(MPI_COMM_WORLD, filename, &viewer));
      LociPetscCall(MatView(m, viewer));
      LociPetscCall(PetscViewerDestroy(&viewer));
      return 0;
    }
  };

  class PetscKspSolver {
  private:
    bool created;
    mutable Petsc::KSP ksp;

  public:
    PetscKspSolver() : created(false) {}

    ~PetscKspSolver() {
      if(created) {
#ifdef PETSC_32_API
        KSPDestroy(&ksp);
#else
        KSPDestroy(ksp);
#endif
      }
    }

    int Clear() {
      if(created) {
#ifdef PETSC_32_API
        LociPetscCall(KSPDestroy(&ksp));
#else
        LociPetscCall(KSPDestroy(ksp));
#endif
        created = false;
      }
      return 0;
    }

    int Create(
               PetscReal reltol, PetscReal abstol, PetscInt maxit,
               char const * options_prefix
               ) {
      if(created) return 0;

      LociPetscCall(KSPCreate(MPI_COMM_WORLD, &ksp));
      LociPetscCall(KSPSetTolerances(
                                     ksp, reltol, abstol, PETSC_CURRENT, maxit
                                     ));
      LociPetscCall(PetscObjectSetOptionsPrefix((PetscObject)ksp, options_prefix));

      PC pc;
      LociPetscCall(KSPGetPC(ksp, &pc));
      LociPetscCall(PCSetOptionsPrefix(pc, options_prefix));

      created = true;
      return 0;
    }

    int GetIterationNumber() const {
      int numIterations;
      LociPetscCall(KSPGetIterationNumber(ksp, &numIterations));
      return numIterations;
    }

    int SetOperators(PetscBlockedMatrix const & m) const {
#ifdef PETSC_35_API
      LociPetscCall(KSPSetOperators(ksp,m.Data(),m.Data()));
#else
      LociPetscCall(KSPSetOperators(ksp,m.Data(),m.Data(),SAME_NONZERO_PATTERN));
#endif
      LociPetscCall(KSPSetFromOptions(ksp));
      return 0;
    }

    int SetOperators(PetscScalarMatrix const & m) const {
#ifdef PETSC_35_API
      LociPetscCall(KSPSetOperators(ksp,m.Data(),m.Data()));
#else
      LociPetscCall(KSPSetOperators(ksp,m.Data(),m.Data(),SAME_NONZERO_PATTERN));
#endif
      LociPetscCall(KSPSetFromOptions(ksp));
      return 0;
    }

    int SetTolerances(
                      real relativeTolerance, real absoluteTolerance, int maxIterations
                      ) const {
      LociPetscCall(KSPSetTolerances(
                                     ksp, relativeTolerance, absoluteTolerance, PETSC_DEFAULT, maxIterations
                                     ));
      return 0;
    }

    int Solve(PetscScalarVector const & b, PetscScalarVector & x) const {
      LociPetscCall(KSPSolve(ksp, b.Data(), x.Data()));
      return 0;
    }

    int Solve(PetscBlockedVector const & b, PetscBlockedVector & x) const {
      LociPetscCall(KSPSolve(ksp, b.Data(), x.Data()));
      return 0;
    }
  };

} // end: namespace Loci

#endif

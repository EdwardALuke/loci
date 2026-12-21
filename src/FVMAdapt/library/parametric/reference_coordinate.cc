//#############################################################################
//#
//# Copyright 2008-2026, Mississippi State University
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

#include <FVMAdapt/parametric/reference_coordinate.h>
#include "exact_geometry.h"
#include "subdivision_internal.h"

#include <stdexcept>
#include <string>

namespace Loci {
namespace FVMAdapt {
  namespace {

    /// Count bits in an integer magnitude, with no sign bit.
    std::size_t bitCount(const Fraction::Integer &value) {
      if(value == 0) return 0 ;
      const Fraction::Integer magnitude = value < 0 ? -value : value ;
      return boost::multiprecision::msb(magnitude)+1 ;
    }

    /// Accumulate resource use without exceeding its limit.
    void charge(std::size_t &used, std::size_t count, std::size_t limit, const char *resource) {
      if(count > limit-used)
        throw std::length_error(std::string("exact construction exceeds ")+resource+" limit: used="+
          std::to_string(used)+", requested="+std::to_string(count)+", limit="+std::to_string(limit)) ;
      used += count ;
    }

    /// Apply the small integer coefficients of a fixed reference frame.
    void addScaled(detail::Exact &sum, int coefficient, const detail::Exact &value) {
      if(coefficient == 1) sum += value ;
      else if(coefficient == -1) sum -= value ;
      else if(coefficient != 0) sum += coefficient*value ;
    }

    /// Boundary embedding, plane and inverse derived from the fixed reference vertices.
    struct ReferenceFrame {
      std::array<int, 3> origin{}, u{}, v{}, normal{} ;
      std::array<unsigned, 2> axes{} ;
      unsigned dimension = 0 ;
      int determinant = 1, planeOffset = 0 ;

      /// Embed a local direction without adding the frame origin.
      detail::ExactPoint embedVector(const detail::ExactPoint &point) const {
        detail::ExactPoint result{} ;
        for(unsigned d = 0; d < 3; ++d) {
          addScaled(result[d], u[d], point[0]) ;
          addScaled(result[d], v[d], point[1]) ;
        }
        return result ;
      }

      /// Embed local coordinates using the fixed origin and two directions.
      ReferencePoint apply(const ReferencePoint &point) const {
        ReferencePoint result ;
        for(unsigned d = 0; d < 3; ++d) {
          detail::Exact value = origin[d] ;
          addScaled(value, u[d], detail::exact(point[0])) ;
          addScaled(value, v[d], detail::exact(point[1])) ;
          result[d] = Fraction(value) ;
        }
        return result ;
      }

      /// Test the supporting plane; the caller checks the reference-domain bounds.
      bool onPlane(const ReferencePoint &point) const {
        detail::Exact residual = planeOffset ;
        for(unsigned d = 0; d < 3; ++d)
          addScaled(residual, normal[d], detail::exact(point[d])) ;
        return residual == 0 ;
      }

      /// Express a direction along the preselected nonsingular axes.
      detail::ExactPoint projectVector(const detail::ExactPoint &point) const {
        detail::ExactPoint result{} ;
        if(dimension == 0) return result ;
        const unsigned a = axes[0], b = axes[1] ;
        if(dimension == 1) result[0] = point[a] ;
        else {
          addScaled(result[0], v[b], point[a]) ;
          addScaled(result[0], -v[a], point[b]) ;
          addScaled(result[1], -u[b], point[a]) ;
          addScaled(result[1], u[a], point[b]) ;
        }

        for(unsigned d = 0; d < dimension; ++d) {
          if(determinant == -1) result[d] = -result[d] ;
          else if(determinant != 1) result[d] /= determinant ;
        }
        return result ;
      }

      /// Recover local coordinates after removing the fixed frame origin.
      ReferencePoint coordinates(const ReferencePoint &point) const {
        ReferencePoint result ;
        if(dimension == 0) return result ;
        const unsigned a = axes[0], b = axes[1] ;
        detail::Exact x = detail::exact(point[a]) ;
        if(origin[a]) x -= origin[a] ;
        std::array<detail::Exact, 2> values{{0,0}} ;
        if(dimension == 1) values[0] = x ;
        else {
          detail::Exact y = detail::exact(point[b]) ;
          if(origin[b]) y -= origin[b] ;
          addScaled(values[0], v[b], x) ;
          addScaled(values[0], -v[a], y) ;
          addScaled(values[1], -u[b], x) ;
          addScaled(values[1], u[a], y) ;
        }

        for(unsigned d = 0; d < dimension; ++d) {
          if(determinant == -1) values[d] = -values[d] ;
          else if(determinant != 1) values[d] /= determinant ;
          result[d] = Fraction(values[d]) ;
        }

        return result ;
      }
    } ;

    /// Derive one affine frame and its inverse from standard 0/1 reference vertices.
    ReferenceFrame makeFrame(const ReferenceElement &element, unsigned first, unsigned second,
                             unsigned last, unsigned dimension) {
      ReferenceFrame frame ;
      frame.dimension = dimension ;
      for(unsigned d = 0; d < 3; ++d) {
        frame.origin[d] = int(element.vertices[first][d]) ;
        if(dimension > 0) frame.u[d] = int(element.vertices[second][d])-frame.origin[d] ;
        if(dimension > 1) frame.v[d] = int(element.vertices[last][d])-frame.origin[d] ;
      }

      if(dimension == 1) {
        frame.normal = {{frame.u[1], -frame.u[0], 0}} ;
        while(frame.u[frame.axes[0]] == 0) ++frame.axes[0] ;
        frame.determinant = frame.u[frame.axes[0]] ;
      } else if(dimension == 2) {
        for(unsigned d = 0; d < 3; ++d)
          frame.normal[d] = frame.u[(d+1)%3]*frame.v[(d+2)%3]-frame.u[(d+2)%3]*frame.v[(d+1)%3] ;
        bool found = false ;
        for(unsigned a = 0; a < 3 && !found; ++a)
          for(unsigned b = a+1; b < 3 && !found; ++b) {
            const int determinant = frame.u[a]*frame.v[b]-frame.u[b]*frame.v[a] ;
            if(determinant == 0) continue ;
            frame.axes = {{a, b}} ;
            frame.determinant = determinant ;
            found = true ;
          }
      }

      for(unsigned d = 0; d < 3; ++d) frame.planeOffset -= frame.normal[d]*frame.origin[d] ;
      return frame ;
    }

    /// Fixed vertices, boundary embeddings and face orientations for one reference shape.
    struct ReferenceData {
      std::array<ReferencePoint, 8> vertices ;
      std::array<ReferenceFrame, 6> boundaries ;
      std::array<ReferenceFrame, 8> orientations ;
    } ;

    /// Exact reference vertices and frames are fixed and shared by all cells.
    const ReferenceData &referenceData(const ReferenceElement &element) {
      static const auto data = [] {
        std::array<ReferenceData, unsigned(Shape::polygon)> result ;
        for(unsigned s = 0; s < result.size(); ++s) {
          const auto &element = referenceElement(Shape(s)) ;
          auto &data = result[s] ;
          for(unsigned v = 0; v < element.vertexCount; ++v)
            for(unsigned d = 0; d < 3; ++d)
              data.vertices[v][d] = Fraction(std::int64_t(element.vertices[v][d])) ;

          for(unsigned b = 0; b < element.boundaryCount; ++b) {
            const auto &face = element.boundaries[b] ;
            data.boundaries[b] = makeFrame(element, face.vertices[0], face.vertices[face.vertexCount > 1 ? 1 : 0],
                face.vertices[face.vertexCount-1], referenceElement(face.shape).dimension) ;
          }

          if(element.dimension <= 2)
            for(unsigned o = 0; o < orientationCount(element.shape); ++o)
              data.orientations[o] = makeFrame(element, orientedVertex(element.shape, o, 0),
                  orientedVertex(element.shape, o, element.vertexCount > 1 ? 1 : 0),
                  orientedVertex(element.shape, o, element.vertexCount-1), element.dimension) ;
        }
        return result ;
      }() ;
      return data[unsigned(element.shape)] ;
    }

    /// Return a reference boundary after checking its index.
    const Boundary &checkedBoundary(const ReferenceElement &element, unsigned boundary) {
      if(boundary >= element.boundaryCount)
        throw std::out_of_range("reference boundary index") ;
      return element.boundaries[boundary] ;
    }

    Fraction::Rational checkedFraction(const Fraction::Integer &numerator, const Fraction::Integer &denominator) {
      if(denominator == 0) throw std::invalid_argument("fraction denominator is zero") ;
      return Fraction::Rational(numerator, denominator) ;
    }

  }

  /// Whole reference coordinates need no fraction reduction.
  Fraction::Fraction(std::int64_t numerator, std::int64_t denominator)
    : value_(denominator == 1 ? Rational(numerator) : checkedFraction(numerator, denominator)) {}

  Fraction::Fraction(const Integer &numerator, const Integer &denominator)
    : value_(checkedFraction(numerator, denominator)) {}

  Fraction::Fraction(const Rational &value)
    : Fraction(boost::multiprecision::numerator(value), boost::multiprecision::denominator(value)) {}

  /// Require numerator and denominator sizes within the exact-arithmetic limit.
  void checkExact(const Fraction &value, const ExactLimits &limits) {
    if(bitCount(value.numerator()) > limits.maxBits || bitCount(value.denominator()) > limits.maxBits)
      throw std::length_error("exact coordinate exceeds its bit limit") ;
  }

  /// Charge exact-arithmetic work against the operation budget.
  void ExactBudget::operations(std::size_t count) {
    charge(operations_, count, limits_.maxOperations, "operation") ;
  }

  /// Charge retained exact data against the memory budget.
  void ExactBudget::retain(std::size_t bytes) {
    charge(bytes_, bytes, limits_.maxBytes, "byte") ;
  }

  Fraction operator+(const Fraction &a, const Fraction &b) {
    return Fraction(Fraction::Rational(a.rational()+b.rational())) ;
  }

  Fraction operator-(const Fraction &a, const Fraction &b) {
    return Fraction(Fraction::Rational(a.rational()-b.rational())) ;
  }

  Fraction operator-(const Fraction &a) {
    return Fraction(Fraction::Rational(-a.rational())) ;
  }

  Fraction operator*(const Fraction &a, const Fraction &b) {
    return Fraction(Fraction::Rational(a.rational()*b.rational())) ;
  }

  Fraction operator/(const Fraction &a, const Fraction &b) {
    if(b.rational() == 0) throw std::domain_error("division by zero fraction") ;
    return Fraction(Fraction::Rational(a.rational()/b.rational())) ;
  }

  bool operator==(const Fraction &a, const Fraction &b) {
    return a.rational() == b.rational() ;
  }

  bool operator!=(const Fraction &a, const Fraction &b) { return !(a == b) ; }

  bool operator<(const Fraction &a, const Fraction &b) {
    return a.rational() < b.rational() ;
  }

  bool operator>(const Fraction &a, const Fraction &b) { return b < a ; }

  bool operator<=(const Fraction &a, const Fraction &b) { return !(b < a) ; }

  bool operator>=(const Fraction &a, const Fraction &b) { return !(a < b) ; }

  /// Convert exact reference coordinates to floating-point coordinates.
  Point approximate(const ReferencePoint &point) {
    return {{point[0].value(), point[1].value(), point[2].value()}} ;
  }

  /// Return the exact coordinates of a standard reference vertex.
  ReferencePoint referenceVertex(Shape shape, unsigned vertex) {
    const ReferenceElement &element = referenceElement(shape) ;
    if(vertex >= element.vertexCount) throw std::out_of_range("reference vertex index") ;
    return referenceData(element).vertices[vertex] ;
  }

  /// Test reference-element bounds without rounding.
  bool containsExact(Shape shape, const ReferencePoint &point) {
    const ReferenceElement &element = referenceElement(shape) ;
    for(unsigned d = 0; d < element.dimension; ++d)
      if(point[d] < 0 || point[d] > 1) return false ;

    for(unsigned d = element.dimension; d < 3; ++d)
      if(point[d] != 0) return false ;
    const Fraction &x = point[0], &y = point[1], &z = point[2] ;
    switch(shape) {
    case Shape::point:
    case Shape::segment:
    case Shape::quad:
    case Shape::hex: return true ;
    case Shape::triangle:
    case Shape::prism: return x <= 1-y ;
    case Shape::tet: return x+y+z <= 1 ;
    case Shape::pyramid: return x <= 1-z && y <= 1-z ;
    case Shape::polygon: break ;
    }
    return false ;
  }

  /// Test whether an exact reference point belongs to a specified boundary.
  bool onBoundary(Shape shape, unsigned boundary, const ReferencePoint &point) {
    const ReferenceElement &element = referenceElement(shape) ;
    const Boundary &face = checkedBoundary(element, boundary) ;
    if(!containsExact(shape, point)) return false ;
    const auto &data = referenceData(element) ;
    if(element.dimension == 1) return point == data.vertices[face.vertices[0]] ;
    return data.boundaries[boundary].onPlane(point) ;
  }

  /// Map exact boundary-local coordinates into the reference cell.
  ReferencePoint boundaryReferencePoint(Shape shape, unsigned boundary,
                                       const ReferencePoint &point) {
    const ReferenceElement &element = referenceElement(shape) ;
    const Boundary &face = checkedBoundary(element, boundary) ;
    if(!containsExact(face.shape, point))
      throw std::invalid_argument("point is outside the reference boundary") ;
    return referenceData(element).boundaries[boundary].apply(point) ;
  }

  /// Recover exact boundary-local coordinates from a reference-cell point.
  ReferencePoint boundaryCoordinates(Shape shape, unsigned boundary,
                                     const ReferencePoint &point) {
    const ReferenceElement &element = referenceElement(shape) ;
    const Boundary &face = checkedBoundary(element, boundary) ;
    if(!onBoundary(shape, boundary, point))
      throw std::invalid_argument("point is not on the chosen reference boundary") ;
    const auto &frame = referenceData(element).boundaries[boundary] ;
    const ReferencePoint result = frame.coordinates(point) ;
    if(!containsExact(face.shape, result) || frame.apply(result) != point)
      throw std::invalid_argument("point is not on the chosen reference boundary") ;
    return result ;
  }

  /// Apply a boundary rotation or reflection in exact coordinates.
  ReferencePoint orientReferencePoint(Shape shape, unsigned orientation,
                                     const ReferencePoint &point) {
    if(orientation >= orientationCount(shape))
      throw std::out_of_range("reference orientation index") ;
    if(!containsExact(shape, point))
      throw std::invalid_argument("point is outside the oriented reference shape") ;
    return referenceData(referenceElement(shape)).orientations[orientation].apply(point) ;
  }

  namespace detail {

    /// Restrict an accepted child placement directly to the oriented parent-face frame.
    Placement boundaryPlacement(Shape parent, const Child &child,
                                unsigned childBoundary, unsigned parentBoundary, unsigned orientation) {
      const auto &childElement = referenceElement(child.shape) ;
      checkedBoundary(childElement, childBoundary) ;
      const auto &parentElement = referenceElement(parent) ;
      const auto &parentFace = checkedBoundary(parentElement, parentBoundary) ;
      if(orientation >= orientationCount(parentFace.shape))
        throw std::out_of_range("reference orientation index") ;
      const auto &source = referenceData(childElement).boundaries[childBoundary] ;
      const auto &target = referenceData(parentElement).boundaries[parentBoundary] ;

      // A prism end has three corner quads. Keep all four vertices in the shared frame.
      if(child.placement.uv) {
        const auto &face = childElement.boundaries[childBoundary] ;
        const auto vertex = [&](unsigned i) {
          const auto p = child.placement.apply(referenceVertex(child.shape, face.vertices[i])) ;
          return orientReferencePoint(parentFace.shape, orientation, boundaryCoordinates(parent, parentBoundary, p)) ;
        } ;
        Placement result ;
        result.origin = vertex(0) ;
        result.columns = {} ;
        for(unsigned i = 0; i < source.dimension; ++i) {
          const auto end = vertex(i == 0 ? 1 : face.vertexCount-1) ;
          for(unsigned d = 0; d < 3; ++d) result.columns[i][d] = end[d]-result.origin[d] ;
        }
        if(face.shape == Shape::quad) result.setOpposite(vertex(2)) ;
        return result ;
      }

      // Map the face origin and active directions without reconstructing its vertices.
      Placement result ;
      result.columns = {{ {{0,0,0}}, {{0,0,0}}, {{0,0,0}} }} ;
      for(unsigned i = 0; i <= source.dimension; ++i) {
        const auto &basis = i == 0 ? source.origin : i == 1 ? source.u : source.v ;
        ExactPoint mapped{} ;
        for(unsigned d = 0; d < 3; ++d) {
          if(i == 0) mapped[d] = exact(child.placement.origin[d]) ;
          for(unsigned j = 0; j < 3; ++j)
            addScaled(mapped[d], basis[j], exact(child.placement.columns[j][d])) ;
        }
        auto offset = mapped ;
        if(i == 0)
          for(unsigned d = 0; d < 3; ++d)
            offset[d] -= target.origin[d] ;
        auto local = target.projectVector(offset) ;

        // Re-embedding rejects off-face associations, including unused coordinates.
        auto restored = target.embedVector(local) ;
        if(i == 0)
          for(unsigned d = 0; d < 3; ++d)
            restored[d] += target.origin[d] ;
        if(restored != mapped)
          throw std::invalid_argument("point is not on the chosen reference boundary") ;

        // Fixed face rotations and reflections preserve the reference domain.
        if(orientation) {
          const auto &frame = referenceData(referenceElement(parentFace.shape)).orientations[orientation] ;
          local = frame.embedVector(local) ;
          if(i == 0)
            for(unsigned d = 0; d < 3; ++d)
              if(frame.origin[d]) local[d] += frame.origin[d] ;
        }

        auto &value = i == 0 ? result.origin : result.columns[i-1] ;
        for(unsigned d = 0; d < 3; ++d) value[d] = Fraction(local[d]) ;
        // The affine basis points must lie within the parent face, not only its plane.
        ReferencePoint point = result.origin ;
        if(i)
          for(unsigned d = 0; d < 3; ++d)
            point[d] = point[d]+value[d] ;
        if(!containsExact(parentFace.shape, point))
          throw std::invalid_argument("point is not on the chosen reference boundary") ;
      }
      return result ;
    }

  }

}
}

// Copyright 2026, Mississippi State University. LGPL-3.0-or-later.

#include "geometry_validity.h"
#include "geometry_bounds.h"
#include <FVMAdapt/parametric/geometry_quality.h>

#include <array>
#include <cmath>
#include <vector>

namespace Loci {
namespace FVMAdapt {
namespace detail {
  namespace {
    using Gradient = std::array<Exact, 3> ;
    using Derivatives = std::array<Bounds, 9> ;

    /// Bernstein coefficients of the three physical derivative columns on a reference box.
    struct DerivativeNet {
      std::array<unsigned, 3> degree ;
      std::vector<Derivatives> values ;

      unsigned stride(unsigned axis) const {
        return axis == 0 ? 1 : axis == 1 ? degree[0]+1 : (degree[0]+1)*(degree[1]+1) ;
      }
    } ;

    /// One fixed reference-basis contribution to a derivative coefficient.
    struct Weight {
      unsigned row, direction, control ;
      Bounds value ;
    } ;

    struct Basis {
      std::array<unsigned, 3> degree ;
      unsigned controls ;
      std::vector<Weight> weights ;
    } ;

    /// Stored control in the edge's local direction.
    const Point &edgeControl(const CubicEdgeUse &edge, unsigned ordinal) {
      return edge.edge->controls()[edge.reversed ? 3-ordinal : ordinal] ;
    }

    /// Native tetrahedral derivatives evaluated over a cube covering the reference tetrahedron.
    std::vector<Gradient> tetGradients(const Gradient &q) {
      const Exact x = q[0], y = (1-x)*q[1], z = (1-x)*(1-q[1])*q[2] ;
      const std::array<Exact, 4> w{{1-x-y-z, x, y, z}} ;
      const std::array<Gradient, 4> dw{{{{-1, -1, -1}}, {{1,0,0}}, {{0,1,0}}, {{0,0,1}}}} ;
      const auto &element = referenceElement(Shape::tet) ;
      std::vector<Gradient> result ;
      for(unsigned i = 0; i < 4; ++i) {
        Gradient value ;

        for(unsigned d = 0; d < 3; ++d) value[d] = 3*w[i]*w[i]*dw[i][d] ;
        result.push_back(std::move(value)) ;
      }
      for(unsigned e = 0; e < 6; ++e)
        for(unsigned endpoint = 0; endpoint < 2; ++endpoint) {
          const unsigned a = element.edges[e][endpoint], b = element.edges[e][1-endpoint] ;
          Gradient value ;
          for(unsigned d = 0; d < 3; ++d) value[d] = 3*w[a]*(2*w[b]*dw[a][d]+w[a]*dw[b][d]) ;
          result.push_back(std::move(value)) ;
        }

      for(unsigned f = 0; f < 4; ++f) {
        const auto &v = element.boundaries[f].vertices ;
        Gradient value ;
        for(unsigned d = 0; d < 3; ++d)
          value[d] = 6*(w[v[1]]*w[v[2]]*dw[v[0]][d]+w[v[0]]*w[v[2]]*dw[v[1]][d]+w[v[0]]*w[v[1]]*dw[v[2]][d]) ;
        result.push_back(std::move(value)) ;
      }
      return result ;
    }

    /// Native prism derivatives; y=(1-x)v covers its triangular cross-section.
    std::vector<Gradient> prismGradients(const Gradient &q) {
      const Exact x = q[0], y = (1-x)*q[1], z = q[2], w = 1-x-y, s = 1-z ;
      const std::array<Exact, 10> basis{{w*w*w, x*x*x, y*y*y, 3*w*w*x, 3*w*x*x, 3*x*x*y, 3*x*y*y, 3*w*y*y, 3*w*w*y, 6*w*x*y}} ;
      const std::array<std::array<Exact, 2>, 10> gradient{{
        {{-3*w*w, -3*w*w}}, {{3*x*x, 0}}, {{0, 3*y*y}},
        {{3*w*w-6*w*x, -6*w*x}}, {{6*w*x-3*x*x, -3*x*x}},
        {{6*x*y, 3*x*x}}, {{3*y*y, 6*x*y}},
        {{-3*y*y, 6*w*y-3*y*y}}, {{-6*w*y, 3*w*w-6*w*y}}, {{6*y*(w-x), 6*x*(w-y)}}
      }} ;

      std::vector<Gradient> result ;
      for(unsigned layer = 0; layer < 2; ++layer) {
        const Exact height = layer ? z : s, sign = layer ? 1 : -1 ;
        const auto add = [&](unsigned i) {
          result.push_back({{height*gradient[i][0], height*gradient[i][1], sign*basis[i]}}) ;
        } ;

        for(unsigned e = 0; e < 3; ++e) {
          add(e) ;
          add(3+2*e) ;
          add(4+2*e) ;
        }
        add(9) ;
      }

      const std::array<Exact, 3> triangle{{w, x, y}} ;
      const std::array<std::array<Exact, 2>, 3> triangleGradient{{{{-1, -1}}, {{1,0}}, {{0,1}}}} ;
      const std::array<Exact, 4> deviation{{s*s*s-s, 3*s*s*z, 3*s*z*z, z*z*z-z}} ;
      const std::array<Exact, 4> derivative{{1-3*s*s, 3*s*s-6*s*z, 6*s*z-3*z*z, 3*z*z-1}} ;
      for(unsigned e = 0; e < 3; ++e)
        for(unsigned i = 0; i < 4; ++i)
          result.push_back({{triangleGradient[e][0]*deviation[i], triangleGradient[e][1]*deviation[i],
          triangle[e]*derivative[i]}}) ;
      return result ;
    }

    /// Pyramid columns Gu/(1-z), Gv/(1-z), Gz; their determinant is the native Jacobian.
    /// The known apex collapse cancels algebraically, so no singular evaluation is needed.
    std::vector<Gradient> pyramidGradients(const Gradient &q) {
      const Exact u = q[0], v = q[1], z = q[2], s = 1-z, ss = s*s, zz = z*z ;
      const auto &quad = referenceElement(Shape::quad) ;
      std::vector<Gradient> result ;
      const auto add = [&](const Exact &overHeight, const Exact &heightDerivative,
                           const Exact &weight, const Exact &du, const Exact &dv) {
        result.push_back({{overHeight*du, overHeight*dv, heightDerivative*weight}}) ;
      } ;

      for(unsigned i = 0; i < 4; ++i) {
        const Exact a = quad.vertices[i][0] ? u : 1-u, b = quad.vertices[i][1] ? v : 1-v ;
        const Exact da = quad.vertices[i][0] ? 1 : -1, db = quad.vertices[i][1] ? 1 : -1 ;
        const Exact n = a*b, f = a*a+b*b-1, g = a+b-1 ;
        add(ss, -3*ss, n*f, da*b*(f+2*a*a), db*a*(f+2*b*b)) ;
        add(3*s*z, 3*ss-6*s*z, n*g, da*b*(g+a), db*a*(g+b)) ;
        add(3*zz, 6*s*z-3*zz, n, da*b, db*a) ;
      }

      const std::array<Exact, 4> t{{u, v, 1-u, 1-v}}, w{{1-v, u, v, 1-u}} ;
      const int tu[4] = {1, 0, -1, 0}, tv[4] = {0, 1, 0, -1}, wu[4] = {0, 1, 0, -1}, wv[4] = {-1,0,1,0} ;
      for(unsigned e = 0; e < 4; ++e) {
        const Exact a = 1-t[e], b = t[e] ;
        const auto blend = [&](const Exact &overHeight, const Exact &heightDerivative, const Exact &weight,
                  const Exact &derivative) {
          add(overHeight, heightDerivative, w[e]*weight, wu[e]*weight+w[e]*derivative*tu[e],
            wv[e]*weight+w[e]*derivative*tv[e]) ;
        } ;

        blend(3*ss, -9*ss, a*a*b, a*a-2*a*b) ;
        blend(3*ss, -9*ss, a*b*b, 2*a*b-b*b) ;
        blend(6*s*z, 6*ss-12*s*z, a*b, a-b) ;
      }
      result.push_back({{0, 0, 3*zz}}) ;
      return result ;
    }

    /// Enclose a fixed rational coefficient without assuming the conversion rounding mode.
    Bounds coefficientBounds(const Exact &value) {
      Bounds result(value.convert_to<double>()) ;
      while(Exact(result.low) > value)
        result.low = std::nextafter(result.low, -std::numeric_limits<double>::infinity()) ;
      while(Exact(result.high) < value)
        result.high = std::nextafter(result.high, std::numeric_limits<double>::infinity()) ;
      return result ;
    }

    /// Construct the fixed basis algebra exactly; these are polynomial coefficients, not a sample test.
    Basis makeBasis(Shape shape) {
      Basis result ;
      result.degree = shape == Shape::tet ? std::array<unsigned, 3>{{2,2,2}} :
        shape == Shape::pyramid ? std::array<unsigned, 3>{{3,3,2}} : std::array<unsigned, 3>{{3,3,3}} ;
      const auto &degree = result.degree ;
      std::vector<std::vector<Gradient>> values ;
      for(unsigned k = 0; k <= degree[2]; ++k)
        for(unsigned j = 0; j <= degree[1]; ++j)
          for(unsigned i = 0; i <= degree[0]; ++i) {
            const Gradient q{{Exact(i)/degree[0], Exact(j)/degree[1], Exact(k)/degree[2]}} ;
            values.push_back(shape == Shape::tet ? tetGradients(q)
                      : shape == Shape::prism ? prismGradients(q)
                      : pyramidGradients(q)) ;
          }
      result.controls = values.front().size() ;

      // These degrees contain the full derivative polynomial in the chosen coordinates.
      // Convert its endpoint/interior values to Bernstein coefficients along each axis.
      for(unsigned axis = 0, step = 1; axis < 3; step *= degree[axis]+1, ++axis)
        for(unsigned row = 0; row < values.size(); ++row)
          if(row/step%(degree[axis]+1) == 0)
            for(unsigned control = 0; control < result.controls; ++control)
              for(unsigned d = 0; d < 3; ++d) {
                const Exact a = values[row][control][d], b = values[row+step][control][d], c = values[row+2*step][control][d] ;
                if(degree[axis] == 2) values[row+step][control][d] = 2*b-(a+c)/2 ;
                else {
                  const Exact e = values[row+3*step][control][d] ;
                  values[row+step][control][d] = (-5*a+18*b-9*c+2*e)/6 ;
                  values[row+2*step][control][d] = (2*a-9*b+18*c-5*e)/6 ;
                }
              }

      for(unsigned row = 0; row < values.size(); ++row)
        for(unsigned control = 0; control < result.controls; ++control)
          for(unsigned d = 0; d < 3; ++d)
            if(values[row][control][d] != 0)
              result.weights.push_back({row, d, control, coefficientBounds(values[row][control][d])}) ;
      return result ;
    }

    /// Reuse only reference-basis weights; no cell geometry or acceptance is shared here.
    const Basis &basis(Shape shape) {
      if(shape == Shape::tet) {
        static const Basis value = makeBasis(Shape::tet) ;
        return value ;
      }
      if(shape == Shape::prism) {
        static const Basis value = makeBasis(Shape::prism) ;
        return value ;
      }
      static const Basis value = makeBasis(Shape::pyramid) ;
      return value ;
    }

    /// Retained tetrahedral controls in the order used by tetGradients.
    std::vector<Point> controls(const CubicTetMap &map) {
      std::vector<Point> result ;
      for(unsigned i = 0; i < 4; ++i)
        result.push_back(edgeControl(map.edges()[i], i == 3 ? 3 : 0)) ;
      for(const auto &edge : map.edges())
        for(unsigned i : {1u, 2u})
          result.push_back(edgeControl(edge, i)) ;
      for(const auto &point : map.faceControls()) result.push_back(point) ;
      return result ;
    }

    /// Retained prism controls in the order used by prismGradients.
    std::vector<Point> controls(const CubicPrismMap &map) {
      std::vector<Point> result ;
      for(unsigned layer = 0; layer < 2; ++layer) {
        for(unsigned e = 0; e < 3; ++e)
          for(unsigned i = 0; i < 3; ++i)
            result.push_back(edgeControl(map.edges()[3*layer+e], i)) ;
        result.push_back(map.faceControls()[layer]) ;
      }
      for(unsigned e = 6; e < 9; ++e)
        for(unsigned i = 0; i < 4; ++i)
          result.push_back(edgeControl(map.edges()[e], i)) ;
      return result ;
    }

    /// Retained pyramid controls in the order used by pyramidGradients.
    std::vector<Point> controls(const CubicPyramidMap &map) {
      std::vector<Point> result ;
      for(unsigned i = 0; i < 4; ++i) {
        result.push_back(edgeControl(map.edges()[i], 0)) ;
        result.push_back(edgeControl(map.edges()[4+i], 1)) ;
        result.push_back(edgeControl(map.edges()[4+i], 2)) ;
      }
      for(unsigned e = 0; e < 4; ++e) {
        result.push_back(edgeControl(map.edges()[e], 1)) ;
        result.push_back(edgeControl(map.edges()[e], 2)) ;
        result.push_back(map.faceControls()[e]) ;
      }
      result.push_back(edgeControl(map.edges()[4], 3)) ;
      return result ;
    }

    /// Apply fixed polynomial weights to the actual retained controls, relative to one origin.
    template<class Map> DerivativeNet derivativeNet(const Map &map) {
      const auto &weights = basis(map.shape()) ;
      auto points = controls(map) ;
      std::vector<std::array<Bounds, 3>> offsets(points.size()) ;
      for(unsigned i = 0; i < points.size(); ++i)
        for(unsigned d = 0; d < 3; ++d)
          offsets[i][d] = Bounds(points[i][d])-Bounds(points.front()[d]) ;
      const auto &degree = weights.degree ;
      DerivativeNet result{degree, std::vector<Derivatives>((degree[0]+1)*(degree[1]+1)*(degree[2]+1))} ;
      for(const auto &term : weights.weights)
        for(unsigned d = 0; d < 3; ++d)
          result.values[term.row][3*term.direction+d] =
          result.values[term.row][3*term.direction+d]+term.value*offsets[term.control][d] ;
      return result ;
    }

    using PositionNet = std::array<std::array<Bounds, 3>, 64> ;

    /// Elevate endpoint rows to cubic rows after the other marked axes have been filled.
    void elevate(PositionNet &net, unsigned axis, unsigned complete) {
      const unsigned step = 1u << (2*axis) ;
      for(unsigned row = 0; row < 64; ++row) {
        const unsigned q[3] = {row%4, row/4%4, row/16} ;
        if(q[axis] != 0) continue ;
        bool available = true ;
        for(unsigned d = 0; d < 3; ++d)
          if(d != axis && !(complete&(1u << d)) && q[d] != 0 && q[d] != 3) available = false ;
        if(!available) continue ;
        const auto a = net[row], b = net[row+3*step] ;
        for(unsigned d = 0; d < 3; ++d) {
          net[row+step][d] = (Bounds(2)*a[d]+b[d])/3 ;
          net[row+2*step][d] = (a[d]+Bounds(2)*b[d])/3 ;
        }
      }
    }

    /// Elevate the three cubic edge blends and subtract their repeated corner blend.
    DerivativeNet derivativeNet(const CubicHexMap &map) {
      const auto &element = referenceElement(Shape::hex) ;
      const Point origin = edgeControl(map.edges()[0], 0) ;
      const auto offset = [&](const Point &point) {
        std::array<Bounds, 3> result ;
        for(unsigned d = 0; d < 3; ++d) result[d] = Bounds(point[d])-Bounds(origin[d]) ;
        return result ;
      } ;

      PositionNet corners{}, position{} ;
      for(unsigned v = 0; v < 8; ++v) {
        const auto q = element.vertices[v] ;
        corners[unsigned(3*q[0]+12*q[1]+48*q[2])] = offset(edgeControl(map.edges()[v], 0)) ;
      }
      unsigned complete = 0 ;
      for(unsigned d = 0; d < 3; ++d) {
        elevate(corners, d, complete) ;
        complete |= 1u << d ;
      }

      for(unsigned n = 0; n < 64; ++n)
        for(unsigned d = 0; d < 3; ++d)
          position[n][d] = Bounds(-2)*corners[n][d] ;
      for(unsigned axis = 0; axis < 3; ++axis) {
        PositionNet blend{} ;
        for(unsigned e = 0; e < 12; ++e) {
          const auto &a = element.vertices[element.edges[e][0]], &b = element.vertices[element.edges[e][1]] ;
          if(a[axis] == b[axis]) continue ;
          unsigned q[3] = {unsigned(3*a[0]), unsigned(3*a[1]), unsigned(3*a[2])} ;
          for(unsigned i = 0; i < 4; ++i) {
            q[axis] = i ;
            blend[q[0]+4*q[1]+16*q[2]] = offset(edgeControl(map.edges()[e], a[axis] ? 3-i : i)) ;
          }
        }

        complete = 1u << axis ;
        for(unsigned d = 0; d < 3; ++d)
          if(d != axis) {
            elevate(blend, d, complete) ;
            complete |= 1u << d ;
          }

        for(unsigned n = 0; n < 64; ++n)
          for(unsigned d = 0; d < 3; ++d)
            position[n][d] = position[n][d]+blend[n][d] ;
      }

      // Derivative rows are quadratic in their own axis; elevate them once for common storage.
      DerivativeNet result{{{3,3,3}}, std::vector<Derivatives>(64)} ;
      for(unsigned axis = 0; axis < 3; ++axis) {
        const unsigned step = 1u << (2*axis) ;
        for(unsigned row = 0; row < 64; ++row)
          if(row/step%4 == 0)
            for(unsigned d = 0; d < 3; ++d) {
              const Bounds a = Bounds(3)*(position[row+step][d]-position[row][d]),
                b = Bounds(3)*(position[row+2*step][d]-position[row+step][d]),
                c = Bounds(3)*(position[row+3*step][d]-position[row+2*step][d]) ;
              result.values[row][3*axis+d] = a ;
              result.values[row+step][3*axis+d] = (a+Bounds(2)*b)/3 ;
              result.values[row+2*step][3*axis+d] = (Bounds(2)*b+c)/3 ;
              result.values[row+3*step][3*axis+d] = c ;
            }
      }
      return result ;
    }

    /// Determinant of the three column-major physical derivative vectors.
    Bounds determinant(const Derivatives &d) {
      return d[0]*(d[4]*d[8]-d[5]*d[7])-d[1]*(d[3]*d[8]-d[5]*d[6])+d[2]*(d[3]*d[7]-d[4]*d[6]) ;
    }

    /// Convex hulls of derivative coefficients enclose every Jacobian on the box.
    Bounds determinantRange(const DerivativeNet &net) {
      auto ranges = net.values.front() ;
      for(const auto &value : net.values)
        for(unsigned d = 0; d < 9; ++d) {
          if(!std::isfinite(value[d].low) || !std::isfinite(value[d].high))
            return {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()} ;
          ranges[d].low = std::min(ranges[d].low, value[d].low) ;
          ranges[d].high = std::max(ranges[d].high, value[d].high) ;
        }
      return determinant(ranges) ;
    }

    /// A negative corner value is a fold witness; positive corners never certify a box.
    bool negativeCorner(const DerivativeNet &net) {
      for(unsigned k : {0u, net.degree[2]})
        for(unsigned j : {0u, net.degree[1]})
          for(unsigned i : {0u, net.degree[0]})
            if(determinant(net.values[i+j*net.stride(1)+k*net.stride(2)]).high < 0) return true ;
      return false ;
    }

    /// Restrict every derivative polynomial to the two halves of one coordinate.
    std::array<DerivativeNet, 2> bisect(const DerivativeNet &net, unsigned axis) {
      std::array<DerivativeNet, 2> result{{{net.degree, std::vector<Derivatives>(net.values.size())},
                                          {net.degree, std::vector<Derivatives>(net.values.size())}}} ;
      const unsigned degree = net.degree[axis], step = net.stride(axis) ;
      for(unsigned row = 0; row < net.values.size(); ++row)
        if(row/step%(degree+1) == 0) {
          std::array<Derivatives, 4> values ;
          for(unsigned i = 0; i <= degree; ++i) values[i] = net.values[row+i*step] ;
          result[0].values[row] = values[0] ;
          result[1].values[row+degree*step] = values[degree] ;
          for(unsigned level = 1; level <= degree; ++level) {
            for(unsigned i = 0; i <= degree-level; ++i)
              for(unsigned d = 0; d < 9; ++d)
                values[i][d] = values[i][d]/2+values[i+1][d]/2 ;
            result[0].values[row+level*step] = values[0] ;
            result[1].values[row+(degree-level)*step] = values[degree-level] ;
          }
        }
      return result ;
    }

    /// Prove positive bounds with limited work; allowed boundary zeros may remain unresolved.
    GeometryValidity certify(DerivativeNet net, JacobianCheckLimits limits, std::size_t &remaining) {
      struct Box {
        DerivativeNet net ;
        unsigned depth ;
      } ;

      std::vector<Box> pending ;
      pending.push_back({std::move(net), 0}) ;
      bool unresolved = false ;
      while(!pending.empty()) {
        if(remaining == 0) return GeometryValidity::unresolved ;
        --remaining ;
        auto box = std::move(pending.back()) ;
        pending.pop_back() ;
        const auto range = determinantRange(box.net) ;
        if(range.high < 0) return GeometryValidity::invalid ;
        if(range.low > 0 && std::isfinite(range.high)) continue ;
        if(negativeCorner(box.net)) return GeometryValidity::invalid ;
        if(box.depth >= limits.maxDepth || !std::isfinite(range.low) || !std::isfinite(range.high)) {
          unresolved = true ;
          continue ;
        }

        auto halves = bisect(box.net, box.depth%3) ;
        pending.push_back({std::move(halves[1]), box.depth+1}) ;
        pending.push_back({std::move(halves[0]), box.depth+1}) ;
      }
      return unresolved ? GeometryValidity::unresolved : GeometryValidity::valid ;
    }
  }

  GeometryValidity cubicValidity(const GeometryMap &geometry, JacobianCheckLimits limits, std::size_t &remaining) {
    if(const auto *map = dynamic_cast<const CubicHexMap *>(&geometry))
      return certify(derivativeNet(*map), limits, remaining) ;
    if(const auto *map = dynamic_cast<const CubicTetMap *>(&geometry))
      return certify(derivativeNet(*map), limits, remaining) ;
    if(const auto *map = dynamic_cast<const CubicPrismMap *>(&geometry))
      return certify(derivativeNet(*map), limits, remaining) ;
    if(const auto *map = dynamic_cast<const CubicPyramidMap *>(&geometry))
      return certify(derivativeNet(*map), limits, remaining) ;
    return GeometryValidity::unresolved ;
  }
}
}
}

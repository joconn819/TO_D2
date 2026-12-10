#include "../Geometry/SampledLevelSet2D.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
  bool close(const double a, const double b, const double tolerance)
  {
    return std::abs(a - b) <= tolerance;
  }

  template <class Exception, class Callable>
  bool throws(Callable &&callable)
  {
    try
      {
        callable();
      }
    catch (const Exception &)
      {
        return true;
      }
    return false;
  }
}

int main()
{
  using topd2::geometry::CellLocation2D;
  using topd2::geometry::Point2D;
  using topd2::geometry::SampledLevelSet2D;

  // phi=x+y-0.5 has an exact piecewise-linear zero contour on this single cell.
  const SampledLevelSet2D diagonal(
    0.0, 1.0, 0.0, 1.0, 2, 2,
    {-0.5, 0.5, 0.5, 1.5});
  if (!close(diagonal.signed_distance({0.2, 0.1}), -0.2, 1e-14) ||
      !close(diagonal.signed_distance({0.8, 0.6}), 0.9, 1e-14))
    {
      std::cerr << "sampled level-set bilinear interpolation failed\n";
      return 1;
    }
  const Point2D gradient = diagonal.gradient({0.4, 0.7});
  if (!close(gradient.x, 1.0, 1e-14) || !close(gradient.y, 1.0, 1e-14))
    {
      std::cerr << "sampled level-set gradient failed\n";
      return 1;
    }
  if (diagonal.classify_cell(0, 0) != CellLocation2D::cut)
    {
      std::cerr << "sampled level-set cut cell classification failed\n";
      return 1;
    }
  const double fraction = diagonal.negative_fraction(0, 0, 128);
  if (!close(fraction, 0.125, 0.005))
    {
      std::cerr << "sampled level-set cut fraction failed\n";
      return 1;
    }
  const auto crossings = diagonal.cell_edge_zero_crossings(0, 0);
  if (crossings.size() != 2 ||
      !close(crossings[0].x + crossings[0].y, 0.5, 1e-14) ||
      !close(crossings[1].x + crossings[1].y, 0.5, 1e-14))
    {
      std::cerr << "sampled level-set edge crossings failed\n";
      return 1;
    }

  const SampledLevelSet2D inside(0, 1, 0, 1, 2, 2,
                                 {-2.0, -1.0, -1.0, -0.5});
  const SampledLevelSet2D outside(0, 1, 0, 1, 2, 2,
                                  {0.5, 1.0, 1.0, 2.0});
  if (inside.classify_cell(0, 0) != CellLocation2D::inside ||
      inside.negative_fraction(0, 0) != 1.0 ||
      outside.classify_cell(0, 0) != CellLocation2D::outside ||
      outside.negative_fraction(0, 0) != 0.0)
    {
      std::cerr << "sampled level-set full-cell classification failed\n";
      return 1;
    }

  const SampledLevelSet2D shared_zero(0, 1, 0, 1, 2, 2,
                                      {0.0, 1.0, -1.0, 1.0});
  const auto shared_crossings = shared_zero.cell_edge_zero_crossings(0, 0);
  if (shared_crossings.size() != 2)
    {
      std::cerr << "sampled level-set zero vertex was not deduplicated\n";
      return 1;
    }

  if (!throws<std::invalid_argument>([] {
        SampledLevelSet2D invalid(0, 1, 0, 1, 1, 2, {0.0, 1.0});
        (void)invalid;
      }) ||
      !throws<std::invalid_argument>([] {
        SampledLevelSet2D invalid(
          0, 1, 0, 1, 2, 2,
          {0.0, 1.0, 1.0, std::numeric_limits<double>::quiet_NaN()});
        (void)invalid;
      }) ||
      !throws<std::out_of_range>([&] {
        (void)diagonal.signed_distance({1.1, 0.0});
      }) ||
      !throws<std::out_of_range>([&] {
        (void)diagonal.classify_cell(1, 0);
      }))
    {
      std::cerr << "sampled level-set invalid input was not rejected\n";
      return 1;
    }

  std::cout << "sampled 2D level-set interpolation, gradient, classification, fractions, and crossings passed\n";
  return 0;
}

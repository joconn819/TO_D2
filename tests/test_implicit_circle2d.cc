#include "../Geometry/ImplicitCircle2D.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main()
{
  using topd2::geometry::CellLocation2D;
  using topd2::geometry::ImplicitCircle2D;
  using topd2::geometry::Point2D;

  const ImplicitCircle2D circle({0.0, 0.0}, 1.0);
  if (std::abs(circle.signed_distance({0.0, 0.0}) + 1.0) > 1e-14 ||
      std::abs(circle.signed_distance({1.0, 0.0})) > 1e-14 ||
      std::abs(circle.signed_distance({2.0, 0.0}) - 1.0) > 1e-14)
    {
      std::cerr << "implicit circle signed-distance convention is incorrect\n";
      return 1;
    }

  if (circle.classify_cell(-0.25, 0.25, -0.25, 0.25) !=
        CellLocation2D::inside ||
      circle.classify_cell(2.0, 3.0, 2.0, 3.0) != CellLocation2D::outside ||
      circle.classify_cell(0.9, 1.1, -0.1, 0.1) != CellLocation2D::cut)
    {
      std::cerr << "implicit circle cell classification failed\n";
      return 1;
    }

  // The circle lies wholly inside this cell although all four corners are
  // outside. A robust classifier must still mark it as cut.
  const ImplicitCircle2D small_circle({0.0, 0.0}, 0.1);
  if (small_circle.classify_cell(-0.25, 0.25, -0.25, 0.25) !=
      CellLocation2D::cut)
    {
      std::cerr << "enclosed implicit circle was missed by its background cell\n";
      return 1;
    }

  const auto close = [](const double a, const double b, const double tolerance) {
    return std::abs(a - b) <= tolerance;
  };
  const double quarter_circle_fraction =
    circle.area_fraction(0.0, 1.0, 0.0, 1.0);
  const double enclosed_circle_fraction =
    small_circle.area_fraction(-0.25, 0.25, -0.25, 0.25);
  if (!close(circle.area_fraction(-1.0, 1.0, -1.0, 1.0),
             std::acos(-1.0) / 4.0,
             2e-14) ||
      !close(quarter_circle_fraction,
             std::acos(-1.0) / 4.0,
             2e-14) ||
      !close(enclosed_circle_fraction,
             std::acos(-1.0) * 0.01 / 0.25,
             2e-14) ||
      ImplicitCircle2D({0.0, 0.0}, 5.0).area_fraction(
        -1.0, 1.0, -1.0, 1.0) != 1.0 ||
      circle.area_fraction(2.0, 3.0, 2.0, 3.0) != 0.0 ||
      circle.area_fraction(1.0, 2.0, -0.5, 0.5) != 0.0)
    {
      std::cerr << "implicit circle rectangle area fractions are incorrect\n";
      return 1;
    }

  const ImplicitCircle2D translated_circle({1.0e6, -2.0e6}, 1.0);
  const double translated_quarter_fraction = translated_circle.area_fraction(
    1.0e6, 1.0e6 + 1.0, -2.0e6, -2.0e6 + 1.0);
  if (!close(translated_quarter_fraction,
             std::acos(-1.0) / 4.0,
             2e-10))
    {
      std::cerr << "translated implicit circle area fraction is unstable\n";
      return 1;
    }

  // The circle crosses the bottom edge while all four cell corners remain
  // outside it; closest-point intersection detection must still retain area.
  const ImplicitCircle2D edge_crossing_circle({0.5, -0.1}, 0.2);
  const double edge_crossing_fraction =
    edge_crossing_circle.area_fraction(0.0, 1.0, 0.0, 1.0);
  if (edge_crossing_circle.classify_cell(0.0, 1.0, 0.0, 1.0) !=
        CellLocation2D::cut ||
      !(edge_crossing_fraction > 0.0 && edge_crossing_fraction < 1.0))
    {
      std::cerr << "circle crossing a cell edge with outside corners was missed\n";
      return 1;
    }

  bool rejected_invalid_radius = false;
  try
    {
      (void)ImplicitCircle2D(Point2D{0.0, 0.0}, 0.0);
    }
  catch (const std::invalid_argument &)
    {
      rejected_invalid_radius = true;
    }
  if (!rejected_invalid_radius)
    {
      std::cerr << "implicit circle accepted a nonpositive radius\n";
      return 1;
    }

  std::cout << "implicit 2D circle signed distance, cell classification, and area fractions passed\n";
  return 0;
}

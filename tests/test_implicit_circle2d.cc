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

  std::cout << "implicit 2D circle signed distance and cell classification passed\n";
  return 0;
}

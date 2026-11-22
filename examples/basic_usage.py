"""Basic use: compute one answer without knowing the paper machinery."""

from _example_support import use_source_checkout

use_source_checkout()

from shapely import Polygon  # noqa: E402

from projectmir import find_largest_rectangle  # noqa: E402


def main() -> None:
    container = Polygon([(0, 0), (6, 0), (6, 4), (0, 4)])
    result = find_largest_rectangle(container)
    if result is None:
        raise RuntimeError("no candidate rectangle was found")

    print(result.geometry.wkt)
    print(f"area:           {result.area:g}")
    print(f"width x height: {result.width:g} x {result.height:g}")
    print(f"orientation:    {result.orientation_degrees:g} degrees")
    print(f"classification: {result.classification}")
    print(f"contained:      {container.covers(result.geometry)}")


if __name__ == "__main__":
    main()

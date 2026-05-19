#include <okn/physics/physics_types.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/physics/shapes/box.hpp>
#include <okn/physics/shapes/capsule.hpp>
#include <okn/physics/shapes/cylinder.hpp>
#include <okn/physics/shapes/cone.hpp>
#include <okn/physics/shapes/hull.hpp>
#include <okn/physics/shapes/mesh.hpp>
#include <okn/physics/shapes/heightfield.hpp>

// This file exists to ensure all shape translation units are compiled
// and linked into the static library. Actual logic lives in each shape's
// dedicated .cpp file.

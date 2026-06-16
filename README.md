# okn-physics (OmniKillerNexus Physics Module)

`okn-physics` 是 OmniKillerNexus 的物理子模块。它以 **Jolt Physics** 为后端，对引擎暴露一个后端无关的纯虚接口 `IPhysicsWorld`：刚体、形状、射线检测、力/冲量/速度控制、关节约束都通过该接口访问，所有 Jolt 代码都被封装在单个 `.cpp` 实现中，不会泄漏到公共头文件（遵循引擎"公共头文件不含第三方头"的规则）。

## 架构

- **`api/physics_world.hpp`** — 纯虚接口 `IPhysicsWorld` 与 `JointDesc`。只依赖 okn 类型，不含任何 Jolt 头文件。
- **`impl/physics_factory.hpp`** — 工厂函数 `make_jolt_physics_world() -> std::unique_ptr<IPhysicsWorld>`。
- **`src/defaults/physics_world_jolt.cpp`** — 唯一的后端实现 `JoltPhysicsWorld`。所有 Jolt 用法都局限在这里；它为每个物体维护一个 okn `RigidBody` "镜像"，每步从 Jolt 同步 transform/velocity，调用方继续使用原有的 `RigidBody` API。
- **数据类型**（被接口和镜像共用）：`physics_types.hpp`（`ICollisionShape` / `ShapeType` / `JointType` / `BodyType` / `Material`）、`dynamics/body.hpp`（`RigidBody`）、`detection/raycast.hpp`（`RaycastHit`）、`shapes/*`。

## 能力

- **物体**：静态 / 运动学 / 动态；质量与惯性覆盖；可逐物体开启 CCD（映射到 Jolt 的 `LinearCast`）。
- **形状**：Box / Sphere / Capsule / ConvexHull / Mesh（三角网格，用于静态几何）。Cone / Cylinder / Heightfield 暂回退为球体，后续按需补齐。
- **查询**：最近命中射线检测。
- **物体控制**：`apply_force` / `apply_force_at` / `apply_torque` / `apply_impulse` / `apply_impulse_at` / `set_linear_velocity` / `set_angular_velocity` / `set_transform`。
- **关节**：`JointDesc{body_a, body_b, type, anchor, axis, min_limit, max_limit, disable_collision}` + `create_joint` / `destroy_joint`，类型映射 Fixed / Ball(Point) / Distance / Hinge / Slider；`disable_collision` 可关闭被连接两物体之间的碰撞。
- **诊断**：`compute_energy()`（动能 + 重力势能）。

## 目录结构
```
include/okn/physics/
  physics_types.hpp
  api/        physics_world.hpp
  impl/       physics_factory.hpp
  dynamics/   body.hpp
  detection/  raycast.hpp
  shapes/     shape.hpp box.hpp sphere.hpp capsule.hpp cylinder.hpp cone.hpp hull.hpp mesh.hpp heightfield.hpp
src/
  defaults/   physics_world_jolt.cpp
  dynamics/   body.cpp
  shapes/     shapes.cpp box.cpp sphere.cpp capsule.cpp cylinder.cpp cone.cpp hull.cpp mesh.cpp heightfield.cpp
samples/
  sample_rigid_stacks.cpp
tests/
  test_main.cpp test_jolt.cpp
CMakeLists.txt
```

## 依赖
- Jolt Physics（vcpkg port `joltphysics`，`find_package(Jolt CONFIG REQUIRED)`，以 `PRIVATE` 链接 `Jolt::Jolt`）。
- okn-core、okn-math。

## CMake 选项
- `BUILD_SAMPLES` (ON/OFF) 构建示例
- `BUILD_TESTS` (ON/OFF) 构建测试

## 构建与测试
顶层 vcpkg manifest 已包含 `joltphysics`。在仓库根用工具链文件配置后构建：
```bash
cmake -S . -B build -G Ninja -DCMAKE_TOOLCHAIN_FILE=<vcpkg>/scripts/buildsystems/vcpkg.cmake
cmake --build build --target okn-physics_tests
./build/bin/okn-physics_tests --test-case="jolt:*"
```

## 用法
```cpp
#include <okn/physics/impl/physics_factory.hpp>

auto world = okn::physics::make_jolt_physics_world();
world->set_gravity({0.0f, -9.81f, 0.0f});

okn::physics::Box ground_shape{ {50.0f, 0.5f, 50.0f} };
okn::physics::RigidBody ground;
ground.type = okn::physics::BodyType::kStatic;
ground.position = {0.0f, -0.5f, 0.0f};
ground.set_shape(&ground_shape);
world->create_body(ground);

okn::physics::Box box_shape{ {0.5f, 0.5f, 0.5f} };
okn::physics::RigidBody body;     // dynamic
body.position = {0.0f, 3.0f, 0.0f};
body.set_shape(&box_shape);
const auto id = world->create_body(body);

for (int i = 0; i < 300; ++i) world->step(1.0f / 60.0f);
const auto* p = world->get_body(id);   // p->position 已从 Jolt 同步
```

## 后续工作
- Cone / Cylinder / Heightfield 形状的原生映射。
- CharacterVirtual 角色控制器、多线程 JobSystem、传感器/触发器与 Layer 过滤、关节马达/弹簧。

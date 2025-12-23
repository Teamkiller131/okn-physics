# okn-physics (OmniKillerNexus Physics Module)

`okn-physics` 是 OmniKillerNexus 的物理子模块，目标支持刚体、角色、布料、流体等多玩法需求，提供可插拔的 Broadphase/解算器/CCD，支持多线程与外部 Job System，对接引擎的日志、性能剖析、序列化与自定义内存分配。

## 功能范围与特性
- 刚体/运动学体基础，预留 CCD（按 Layer/Tag 配置）。
- 形状：Box/Sphere/Capsule/Cylinder/Cone/Hull/Mesh/Heightfield。
- Broadphase：SAP、BVH/DBVT、Grid 等多实现并行存在，可运行时选择。
- 窄相：GJK/EPA、SAT、Raycast/Sweep/Overlap。
- 解算器：接口抽象，预留 PGS/Sequential Impulses/XPBD，支持岛屿、睡眠管理。
- 角色控制器：内置胶囊、坡度/阶梯处理（占位可扩展）。
- 布料、流体：占位目录，后续实现。
- 多线程与 Job System：接口适配，任务化调度 Broadphase/Narrowphase/Solver。
- 可观测性：日志/剖析 hook，对接 okn-core；DebugDraw 接口；序列化/反序列化接口。
- 内存：可使用 okn-memory 自定义分配器/池/arena。

## 目录结构
```
include/okn/physics/
  api.hpp
  config.hpp
  common/        types.hpp constants.hpp ids.hpp layers.hpp filters.hpp settings.hpp
  math/          mass_properties.hpp inertia.hpp
  shapes/        shape.hpp box.hpp sphere.hpp capsule.hpp cylinder.hpp cone.hpp hull.hpp mesh.hpp heightfield.hpp
  broadphase/    broadphase.hpp broadphase_registry.hpp broadphase_sap.hpp broadphase_bvh.hpp broadphase_dbvt.hpp broadphase_grid.hpp
  detection/     collision_dispatch.hpp contact_manifold.hpp gjk.hpp epa.hpp sat.hpp raycast.hpp sweep.hpp overlap.hpp
  ccd/           ccd_config.hpp ccd_toi.hpp ccd_dispatch.hpp
  dynamics/      body.hpp body_desc.hpp island_builder.hpp integrator.hpp sleep.hpp
  solver/        solver.hpp solver_registry.hpp solver_pgs.hpp solver_xpbd.hpp
  joints/        joint.hpp joint_ball.hpp joint_hinge.hpp joint_slider.hpp joint_distance.hpp joint_6dof.hpp
  character/     character_controller.hpp character_capsule.hpp character_settings.hpp
  cloth/         cloth.hpp cloth_settings.hpp
  fluids/        fluid.hpp fluid_settings.hpp
  job/           job_system_iface.hpp
  serialization/ serialize.hpp deserialize.hpp
  debug/         debug_draw.hpp
  profile/       profile_hooks.hpp
  log/           log_hooks.hpp

src/
  api.cpp config.cpp
  common/        types.cpp constants.cpp ids.cpp layers.cpp filters.cpp settings.cpp
  math/          mass_properties.cpp inertia.cpp
  shapes/        shape.cpp box.cpp sphere.cpp capsule.cpp cylinder.cpp cone.cpp hull.cpp mesh.cpp heightfield.cpp
  broadphase/    broadphase.cpp broadphase_registry.cpp broadphase_sap.cpp broadphase_bvh.cpp broadphase_dbvt.cpp broadphase_grid.cpp
  detection/     collision_dispatch.cpp contact_manifold.cpp gjk.cpp epa.cpp sat.cpp raycast.cpp sweep.cpp overlap.cpp
  ccd/           ccd_config.cpp ccd_toi.cpp ccd_dispatch.cpp
  dynamics/      body.cpp body_desc.cpp island_builder.cpp integrator.cpp sleep.cpp
  solver/        solver.cpp solver_registry.cpp solver_pgs.cpp solver_xpbd.cpp
  joints/        joint.cpp joint_ball.cpp joint_hinge.cpp joint_slider.cpp joint_distance.cpp joint_6dof.cpp
  character/     character_controller.cpp character_capsule.cpp character_settings.cpp
  cloth/         cloth.cpp cloth_settings.cpp
  fluids/        fluid.cpp fluid_settings.cpp
  job/           job_system_iface.cpp
  serialization/ serialize.cpp deserialize.cpp
  debug/         debug_draw.cpp
  profile/       profile_hooks.cpp
  log/           log_hooks.cpp

samples/
  sample_rigid_stacks.cpp
  sample_ccd.cpp
  sample_character.cpp
  sample_broadphase_compare.cpp
  sample_fluids_cloth_placeholder.cpp

tests/
  test_shapes.cpp test_broadphase.cpp test_detection.cpp test_ccd.cpp
  test_dynamics.cpp test_solver.cpp test_character.cpp test_serialization.cpp test_fixtures.cpp
CMakeLists.txt
```

## CMake 选项（顶层）
- `BUILD_SAMPLES` (ON/OFF) 构建示例
- `BUILD_TESTS` (ON/OFF) 构建测试
- `OKN_PHYSICS_ENABLE_CCD` (ON/OFF) 启用 CCD 管线
- `OKN_PHYSICS_ENABLE_CHARACTER` (ON/OFF) 启用角色控制器
- `OKN_PHYSICS_ENABLE_CLOTH` (ON/OFF) 启用布料占位
- `OKN_PHYSICS_ENABLE_FLUIDS` (ON/OFF) 启用流体占位
- `OKN_PHYSICS_ENABLE_MULTITHREAD` (ON/OFF) 启用多线程支持
- `OKN_PHYSICS_USE_JOB_SYSTEM` (ON/OFF) 接入外部 Job System
- `OKN_PHYSICS_ENABLE_DEBUG_DRAW` (ON/OFF) 启用 DebugDraw 接口
- `OKN_PHYSICS_ENABLE_PROFILE` (ON/OFF) 启用剖析 hook
- `OKN_PHYSICS_ENABLE_LOG` (ON/OFF) 启用日志 hook
- `OKN_PHYSICS_ENABLE_SERIALIZATION` (ON/OFF) 启用序列化接口
- `OKN_PHYSICS_USE_CUSTOM_ALLOCATOR` (ON/OFF) 使用自定义分配器（对接 okn-memory）

## 构建
```bash
mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Debug ..
cmake --build . -j
```

## 使用与集成要点
- 通过 `config.hpp` 选择模式（回合制/帧同步/实时）、步进策略、Broadphase/解算器/CCD 策略。
- 通过 `job_system_iface` 注入外部 Job System，实现并行化 Broadphase/Narrowphase/Solver。
- 通过 `log_hooks` / `profile_hooks` / `serialize` 接口对接 okn-core 日志、剖析与序列化。
- 内存可用 `OKN_PHYSICS_USE_CUSTOM_ALLOCATOR` 对接 okn-memory，为碰撞对、接触缓存、BVH 节点等提供池/arena。

## 现状与扩展
- 布料、流体为占位目录，后续逐步补充实现。
- 角色控制器/CCD/Broadphase/解算器均采用接口 + 注册表，可按需替换或并存对比。
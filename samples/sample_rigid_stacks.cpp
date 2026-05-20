#include <okn/physics/world.hpp>
#include <okn/physics/dynamics/body.hpp>
#include <okn/physics/shapes/sphere.hpp>
#include <okn/math/algebra/vec3.hpp>
#include <cstdio>
#include <cmath>
#include <vector>
using namespace okn::physics;using okn::math::Vec3;
struct Spring{u32 a,b;float rest=1.0f,stiff=100.0f,damp=3.0f;Vec3 la{0,0.5f,0},lb{0,-0.5f,0};};
static float energy(PhysicsWorld& w,std::vector<Spring>& ss){float e=0;
for(u32 i=0;i<w.body_count();++i){auto*b=w.get_body(i);if(!b||b->type==BodyType::kStatic)continue;
float ke=0.5f*b->mass*(b->linear_velocity.x*b->linear_velocity.x+b->linear_velocity.y*b->linear_velocity.y+b->linear_velocity.z*b->linear_velocity.z);
e+=ke+b->mass*9.81f*b->position.y;}
for(auto&s:ss){auto*a=w.get_body(s.a);auto*b=w.get_body(s.b);if(!a||!b)continue;
Vec3 aa{a->position.x+s.la.x,a->position.y+s.la.y,a->position.z+s.la.z};
Vec3 ab{b->position.x+s.lb.x,b->position.y+s.lb.y,b->position.z+s.lb.z};
float dx=aa.x-ab.x,dy=aa.y-ab.y,dz=aa.z-ab.z,d=std::sqrt(dx*dx+dy*dy+dz*dz);
if(d<0.0001f)continue;float ext=d-s.rest;e+=0.5f*s.stiff*ext*ext;}return e;}
static void springs(PhysicsWorld& w,std::vector<Spring>& ss){for(auto&s:ss){
auto*a=w.get_body(s.a);auto*b=w.get_body(s.b);if(!a||!b)continue;
Vec3 aa{a->position.x+s.la.x,a->position.y+s.la.y,a->position.z+s.la.z};
Vec3 ab{b->position.x+s.lb.x,b->position.y+s.lb.y,b->position.z+s.lb.z};
float dx=aa.x-ab.x,dy=aa.y-ab.y,dz=aa.z-ab.z,d=std::sqrt(dx*dx+dy*dy+dz*dz);
if(d<0.0001f)continue;Vec3 dir{dx/d,dy/d,dz/d};float ext=d-s.rest;
float fm=s.stiff*ext;float vr=(a->linear_velocity.x-b->linear_velocity.x)*dir.x+(a->linear_velocity.y-b->linear_velocity.y)*dir.y+(a->linear_velocity.z-b->linear_velocity.z)*dir.z;
float df=s.damp*vr;Vec3 f{dir.x*(fm+df),dir.y*(fm+df),dir.z*(fm+df)};
a->apply_force({-f.x,-f.y,-f.z},aa);b->apply_force({f.x,f.y,f.z},ab);}}
int main(){std::printf("=== Physics Spring + Energy Demo ===\n\n");
PhysicsWorld w;w.set_gravity({0,-9.81f,0});
Sphere ground_shape(10.0f);Sphere ball_shape(0.5f);Sphere spring_shape(0.3f);
RigidBody g;g.type=BodyType::kStatic;g.position={0,-2,0};g.set_shape(&ground_shape);w.create_body(g);
RigidBody r;r.type=BodyType::kStatic;r.position={4,-1,0};r.set_shape(&ground_shape);w.create_body(r);
RigidBody p;p.type=BodyType::kStatic;p.position={3,2,0};p.set_shape(&ball_shape);w.create_body(p);
RigidBody b;b.position={2,4,0};b.mass=1.0f;b.inv_mass=1.0f;b.set_shape(&ball_shape);u32 bid=w.create_body(b);
RigidBody sb;sb.position={3,0.5f,0};sb.mass=0.5f;sb.inv_mass=2.0f;sb.set_shape(&spring_shape);u32 sid=w.create_body(sb);
std::vector<Spring> ss;ss.push_back({3,sid,2.0f,60.0f,2.0f,{0,1,0},{0,-0.5f,0}});
float ie=energy(w,ss);std::printf("Initial energy: %.1f J\n",ie);
std::printf("%4s %8s %8s %8s %8s\n","Step","BallY","SpBallY","Energy","DE%");
for(int st=0;st<300;++st){for(auto*x:{w.get_body(bid),w.get_body(sid)})if(x)x->force_accumulator={0,0,0};
springs(w,ss);w.step(0.016f);
if(st%20==0){float e=energy(w,ss);auto*bp=w.get_body(bid);auto*sp=w.get_body(sid);
std::printf("%4d %8.2f %8.2f %8.1f %+7.1f%%\n",st,bp->position.y,sp->position.y,e,(e-ie)/ie*100.0f);}}
float fe=energy(w,ss);bool ok=std::abs(fe-ie)/ie<0.3f;
std::printf("\nFinal energy: %.1f J (%.1f%%)\n",fe,(fe-ie)/ie*100.0f);
std::printf("Physics: %s\n",ok?"PASSED (energy conserved)":"WARNING (drift)");
return 0;}
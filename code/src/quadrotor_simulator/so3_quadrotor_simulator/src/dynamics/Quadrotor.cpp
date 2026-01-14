#include "quadrotor_simulator/Quadrotor.h"
#include "ode/boost/numeric/odeint.hpp"
#include <Eigen/Geometry>
#include <boost/bind.hpp>
#include <iostream>

#include <ros/ros.h>
namespace odeint = boost::numeric::odeint;

namespace QuadrotorSimulator
{

Quadrotor::Quadrotor(void)
{
  alpha0     = 48; // degree    //螺旋桨的初始攻角 
  g_         = 9.81;            //重力加速度                      
  mass_      = 0.98; // 四旋翼飞行器的质量
  double Ixx = 2.64e-3, Iyy = 2.64e-3, Izz = 4.96e-3;    //惯性矩参数
  prop_radius_ = 0.062;          //螺旋桨半径
  J_           = Eigen::Vector3d(Ixx, Iyy, Izz).asDiagonal();   // 惯性矩阵

  kf_ = 8.98132e-9;                            //螺旋桨推力系数
  km_ = 0.07 * (3 * prop_radius_) * kf_;       //螺旋桨力矩系数

  arm_length_          = 0.26;             
  motor_time_constant_ = 1.0 / 30;         
  min_rpm_             = 1200;             
  max_rpm_             = 35000;            

  state_.x = Eigen::Vector3d::Zero();        
  state_.v         = Eigen::Vector3d::Zero();
  state_.R         = Eigen::Matrix3d::Identity();
  state_.omega     = Eigen::Vector3d::Zero();
  state_.motor_rpm = Eigen::Array4d::Zero();

  external_force_.setZero();
  external_moment_.setZero();

  updateInternalState();
  input_ = Eigen::Array4d::Zero();
}

void Quadrotor::updateInternalState(void)
{
  for (int i = 0; i < 3; i++)
  {
    internal_state_[0 + i]  = state_.x(i);
    internal_state_[3 + i]  = state_.v(i);
    internal_state_[6 + i]  = state_.R(i, 0);
    internal_state_[9 + i]  = state_.R(i, 1);
    internal_state_[12 + i] = state_.R(i, 2);
    internal_state_[15 + i] = state_.omega(i);
  }

  internal_state_[18] = state_.motor_rpm(0);
  internal_state_[19] = state_.motor_rpm(1);
  internal_state_[20] = state_.motor_rpm(2);
  internal_state_[21] = state_.motor_rpm(3);
}

void Quadrotor::step(double dt) 
{
  auto save = internal_state_;

  odeint::integrate(boost::ref(*this), internal_state_, 0.0, dt, dt);   

  for (int i = 0; i < 22; ++i)     
  {
    if (std::isnan(internal_state_[i]))
    {
      std::cout << "dump " << i << " << pos ";
      for (int j = 0; j < 22; ++j)
      {
        std::cout << save[j] << " ";
      }
      std::cout << std::endl;
      internal_state_ = save;
      break;
    }
  }

  for (int i = 0; i < 3; i++)
  {
    state_.x(i) = internal_state_[0 + i];
    state_.v(i) = internal_state_[3 + i];
    state_.R(i, 0) = internal_state_[6 + i];
    state_.R(i, 1) = internal_state_[9 + i];
    state_.R(i, 2) = internal_state_[12 + i];
    state_.omega(i) = internal_state_[15 + i];
  }
  state_.motor_rpm(0) = internal_state_[18];
  state_.motor_rpm(1) = internal_state_[19];
  state_.motor_rpm(2) = internal_state_[20];
  state_.motor_rpm(3) = internal_state_[21];

  // Re-orthonormalize R
  Eigen::LLT<Eigen::Matrix3d> llt(state_.R.transpose() * state_.R);
  Eigen::Matrix3d P = llt.matrixL();
  state_.R = state_.R * P.inverse();

  if (state_.x(2) < 0.0 && state_.v(2) < 0)   
  {
    state_.x(2) = 0;
    state_.v(2) = 0;
  }
  updateInternalState();
}

void Quadrotor::operator()(const Quadrotor::InternalState& x,
                      Quadrotor::InternalState& dxdt, const double /* t */)
{
  State cur_state;
  for (int i = 0; i < 3; i++)    
  {
    cur_state.x(i) = x[0 + i];
    cur_state.v(i) = x[3 + i];
    cur_state.R(i, 0) = x[6 + i];
    cur_state.R(i, 1) = x[9 + i];
    cur_state.R(i, 2) = x[12 + i];
    cur_state.omega(i) = x[15 + i];
  }
  for (int i = 0; i < 4; i++)
    cur_state.motor_rpm(i) = x[18 + i];

  Eigen::LLT<Eigen::Matrix3d> llt(cur_state.R.transpose() * cur_state.R);
  Eigen::Matrix3d P = llt.matrixL();
  Eigen::Matrix3d R = cur_state.R * P.inverse();

  Eigen::Vector3d x_dot, v_dot, omega_dot;  
  Eigen::Matrix3d R_dot;                    
  Eigen::Array4d motor_rpm_dot;            
  Eigen::Vector3d vnorm;                    
  Eigen::Array4d motor_rpm_sq;             
  Eigen::Matrix3d omega_vee(Eigen::Matrix3d::Zero());    

  omega_vee(2, 1) = cur_state.omega(0);   
  omega_vee(1, 2) = -cur_state.omega(0);
  omega_vee(0, 2) = cur_state.omega(1);
  omega_vee(2, 0) = -cur_state.omega(1);
  omega_vee(1, 0) = cur_state.omega(2);
  omega_vee(0, 1) = -cur_state.omega(2);

  motor_rpm_sq = cur_state.motor_rpm.array().square();    

  double thrust = kf_ * motor_rpm_sq.sum();  

  Eigen::Vector3d moments;  
  moments(0) = kf_ * (motor_rpm_sq(2) - motor_rpm_sq(3)) * arm_length_;
  moments(1) = kf_ * (motor_rpm_sq(1) - motor_rpm_sq(0)) * arm_length_;
  moments(2) = km_ * (motor_rpm_sq(0) + motor_rpm_sq(1) - motor_rpm_sq(2) - motor_rpm_sq(3));

  double resistance = 0.1 * 3.14159265 * (arm_length_ * arm_length_) * cur_state.v.norm() * cur_state.v.norm();

  x_dot = cur_state.v;

  // ================== 动力学补全 ==================
  Eigen::Vector3d thrust_vec = R * Eigen::Vector3d(0, 0, -thrust);
  Eigen::Vector3d gravity(0, 0, -g_ * mass_);
  Eigen::Vector3d air_resistance = -resistance * cur_state.v;
  Eigen::Vector3d external_force = external_force_;
  v_dot = (gravity + thrust_vec + external_force + air_resistance) / mass_;
  acc_ = v_dot;

  R_dot = R * omega_vee;

  Eigen::Vector3d total_torque = moments;
  Eigen::Vector3d coriolis = cur_state.omega.cross(J_ * cur_state.omega);
  Eigen::Vector3d external_moment = external_moment_;
  omega_dot = J_.inverse() * (total_torque - coriolis + external_moment);
  // ===============================================

  motor_rpm_dot = (input_ - cur_state.motor_rpm) / motor_time_constant_;

  for (int i = 0; i < 3; i++)
  {
    dxdt[0 + i]  = x_dot(i);
    dxdt[3 + i]  = v_dot(i);
    dxdt[6 + i]  = R_dot(i, 0);
    dxdt[9 + i]  = R_dot(i, 1);
    dxdt[12 + i] = R_dot(i, 2);
    dxdt[15 + i] = omega_dot(i);
  }
  for (int i = 0; i < 4; i++)
  {
    dxdt[18 + i] = motor_rpm_dot(i);
  }
  for (int i = 0; i < 22; ++i)
  {
    if (std::isnan(dxdt[i]))
    {
      dxdt[i] = 0;
      //      std::cout << "nan apply to 0 for " << i << std::endl;
    }
  }
}

void Quadrotor::setInput(double u1, double u2, double u3, double u4)  //用于设置四旋翼飞行器的输入
{
  input_(0) = u1;
  input_(1) = u2;
  input_(2) = u3;
  input_(3) = u4;
  for (int i = 0; i < 4; i++)
  {
    if (std::isnan(input_(i)))
    {
      input_(i) = (max_rpm_ + min_rpm_) / 2;
      std::cout << "NAN input ";
    }
    if (input_(i) > max_rpm_)
      input_(i) = max_rpm_;
    else if (input_(i) < min_rpm_)
      input_(i) = min_rpm_;
  }
}

const Quadrotor::State& Quadrotor::getState(void) const
{
  return state_;
}

void Quadrotor::setState(const Quadrotor::State& state)    //用于获取四旋翼飞行器当前的外部可观察状态
{
  state_.x         = state.x;
  state_.v         = state.v;
  state_.R         = state.R;
  state_.omega     = state.omega;
  state_.motor_rpm = state.motor_rpm;

  updateInternalState();
}

void Quadrotor::setStatePos(const Eigen::Vector3d& Pos)   //设置四旋翼飞行器的位置状态
{
  state_.x = Pos;

  updateInternalState();
}

double Quadrotor::getMass(void) const   //获取四旋翼飞行器的质量
{
  return mass_;
}

void Quadrotor::setMass(double mass)   //设置四旋翼飞行器的质量
{
  mass_ = mass;
}

double Quadrotor::getGravity(void) const   //获取四旋翼飞行器所处环境的重力加速度
{
  return g_;
}


void Quadrotor::setGravity(double g)   //用于设置四旋翼飞行器所处环境的重力加速度
{
  g_ = g;
}

const Eigen::Matrix3d& Quadrotor::getInertia(void) const   //用于获取四旋翼飞行器的惯性矩阵
{
  return J_;
}

void Quadrotor::setInertia(const Eigen::Matrix3d& inertia)   //设置四旋翼飞行器的惯性矩阵
{
  if (inertia != inertia.transpose())
  {
    std::cerr << "Inertia matrix not symmetric, not setting" << std::endl;
    return;
  }
  J_ = inertia;
}

double Quadrotor::getArmLength(void) const   //用于获取四旋翼飞行器的螺旋桨臂长
{
  return arm_length_;
}


void Quadrotor::setArmLength(double d)    //用于设置四旋翼飞行器的螺旋桨臂长
{
  if (d <= 0)
  {
    std::cerr << "Arm length <= 0, not setting" << std::endl;
    return;
  }

  arm_length_ = d;
}

double Quadrotor::getPropRadius(void) const   //设置四旋翼飞行器的螺旋桨半径
{
  return prop_radius_;
}

void Quadrotor::setPropRadius(double r)    //用于获取四旋翼飞行器的螺旋桨半径
{
  if (r <= 0)
  {
    std::cerr << "Prop radius <= 0, not setting" << std::endl;
    return;
  }
  prop_radius_ = r;
}

double Quadrotor::getPropellerThrustCoefficient(void) const   //用于获取四旋翼飞行器的螺旋桨推力系数
{
  return kf_;
}


void Quadrotor::setPropellerThrustCoefficient(double kf)   //用于设置四旋翼飞行器的螺旋桨推力系数
{
  if (kf <= 0)
  {
    std::cerr << "Thrust coefficient <= 0, not setting" << std::endl;
    return;
  }

  kf_ = kf;
}

double Quadrotor::getPropellerMomentCoefficient(void) const    //获取四旋翼飞行器的螺旋桨力矩系数
{
  return km_;
}


void Quadrotor::setPropellerMomentCoefficient(double km)   //设置四旋翼飞行器的螺旋桨力矩系数
{
  if (km <= 0)
  {
    std::cerr << "Moment coefficient <= 0, not setting" << std::endl;
    return;
  }

  km_ = km;
}

double Quadrotor::getMotorTimeConstant(void) const    //获取四旋翼飞行器的电机时间常数
{
  return motor_time_constant_;
}

void Quadrotor::setMotorTimeConstant(double k)    //用于设置四旋翼飞行器的电机时间常数
{
  if (k <= 0)
  {
    std::cerr << "Motor time constant <= 0, not setting" << std::endl;
    return;
  }

  motor_time_constant_ = k;
}

const Eigen::Vector3d& Quadrotor::getExternalForce(void) const    //用于获取四旋翼飞行器所受的外部力
{
  return external_force_;
}


void Quadrotor::setExternalForce(const Eigen::Vector3d& force)   //用于设置四旋翼飞行器所受的外部力
{
  external_force_ = force;
}

const Eigen::Vector3d& Quadrotor::getExternalMoment(void) const    //用于获取四旋翼飞行器所受的外部力矩
{
  return external_moment_;
}

void Quadrotor::setExternalMoment(const Eigen::Vector3d& moment)   //用于设置四旋翼飞行器所受的外部力矩
{
  external_moment_ = moment;
}

double Quadrotor::getMaxRPM(void) const     //用于获取四旋翼飞行器电机的最大转速
{
  return max_rpm_;
}

void Quadrotor::setMaxRPM(double max_rpm)   
{
  if (max_rpm <= 0)
  {
    std::cerr << "Max rpm <= 0, not setting" << std::endl;
    return;
  }
  max_rpm_ = max_rpm;
}

double Quadrotor::getMinRPM(void) const  //用于获取四旋翼飞行器电机的最小转速
{
  return min_rpm_;
}

void Quadrotor::setMinRPM(double min_rpm)
{
  if (min_rpm < 0)
  {
    std::cerr << "Min rpm < 0, not setting" << std::endl;
    return;
  }
  min_rpm_ = min_rpm;
}



Eigen::Vector3d Quadrotor::getAcc() const
{
  return acc_;
}

}
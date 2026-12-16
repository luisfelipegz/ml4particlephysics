#pragma once

#include <cmath>
#include <stdexcept>
#include <limits>

namespace ml4particlephysics{

struct FourVector {
  double energy{0.0};
  double px{0.0};
  double py{0.0};
  double pz{0.0};

  // Calculate the magnitude squared of the spatial momentum.
  double momentum_squared() const {
    return px*px + py*py + pz*pz;
  }

  // Calculate the magnitude of the spatial momentum
  double momentum() const {
    return std::sqrt(momentum_squared());
  }

  // Calculate the transverse momentum.
  double pt() const {
    return std::hypot(px, py);
  }

  // Calculate the invariant mass squared.
  double mass_squared() const {
    return energy*energy - momentum_squared();
  }

  // Calculate the invariant mass.
  double mass() const {
    double m2 = mass_squared();
    if (m2 < 0.0){
      throw std::domain_error("Invariant mass is undefined for spacelike four-vectors.");
    }
    return std::sqrt(m2);
  }

  // Calculate the azimuthal angle in radians.
  double phi() const {
    return std::atan2(py, px);
  }

  // Calculate the pseudorapidity.
  double eta() const {
    double transverse = pt();

    // Handle particles moving exactly along the z-axis
    if (transverse == 0){
      if (pz == 0){
        throw std::domain_error("Pseudorapidity is undefined for zero momentum.");
      }
      double infinity = std::numeric_limits<double>::infinity();
      return pz > 0.0 ? infinity : -infinity;
    }

    return std::asinh(pz / transverse);
  }

  // Calculate the rapidity
  double rapidity() const {
    // Require positive energy and a valid longitudinal component
    if (energy <= 0.0 || std::abs(pz) > energy){
      throw std::domain_error("Rapidity is undefined for these energy and pz values.");
    }

    // Handle particles moving at the speed of light along z
    if (std::abs(pz) == energy){
      double infinity = std::numeric_limits<double>::infinity();
      return pz > 0.0 ? infinity : -infinity;
    }

    return 0.5*(std::log(energy + pz) - std::log(energy - pz));
  }

  // Calculate the Minkowski dot product with another four-vector.
  double dot(const FourVector& other) const {
    return energy * other.energy - px * other.px - py * other.py - pz * other.pz;
  }

  // Add two four-vectors
  FourVector operator+(const FourVector & other) const {
    return {energy+other.energy, px+other.px, py+other.py, pz+other.pz};
  }

  // Add another four-vector to this one.
  FourVector& operator+=(const FourVector& other) {
    energy += other.energy;
    px += other.px;
    py += other.py;
    pz += other.pz;
    return *this;
  }
  
  // Subtract two four-vectors
  FourVector operator-(const FourVector & other) const {
    return {energy-other.energy, px-other.px, py-other.py, pz-other.pz};
  }

  // Subtract another four-vector from this one.
  FourVector& operator-=(const FourVector& other) {
    energy -= other.energy;
    px -= other.px;
    py -= other.py;
    pz -= other.pz;
    return *this;
  }  

  // Multiply a four-vector by a scalar.
  FourVector operator*(double scalar) const {
    return {energy * scalar, px * scalar, py * scalar, pz * scalar};
  }

  // Multiply this four-vector by a scalar.
  FourVector& operator*=(double scalar) {
    energy *= scalar;
    px *= scalar;
    py *= scalar;
    pz *= scalar;
    return *this;
  }

  // Divide a four-vector by a nonzero scalar.
  FourVector operator/(double scalar) const {
    if (scalar == 0.0) {
      throw std::domain_error("Cannot divide a four-vector by zero.");
    }

    return {energy / scalar, px / scalar, py / scalar, pz / scalar};
  }

  // Divide this four-vector by a nonzero scalar.
  FourVector& operator/=(double scalar) {
    if (scalar == 0.0) {
      throw std::domain_error("Cannot divide a four-vector by zero.");
    }

    energy /= scalar;
    px /= scalar;
    py /= scalar;
    pz /= scalar;
    return *this;
  }

};

// Multiply a scalar by a four-vector.
inline FourVector operator*(double scalar, const FourVector& vector) {
  return vector * scalar;
}

} // namespace ml4particlephysics
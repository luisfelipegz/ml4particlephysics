#include <cassert>
#include <cmath>
#include <stdexcept>
#include "ml4particlephysics/FourVector.hpp"

int main(){
  // Define a four-momentum in GeV
  ml4particlephysics::FourVector p{10.0, 3.0, 4.0, 0.0};

  // Expected three-momentum squared: 9+16=25
  assert(p.momentum_squared() == 25.0);

  // Expected three-momentum magnitude: sqrt(25)=5.
  assert(p.momentum() == 5.0);

  // Expected invariant mass squared: 100-9-16=75
  assert(p.mass_squared() == 75.0);

  // Expected invariant mass: sqrt(75).
  assert(std::abs(p.mass())-std::sqrt(75.0) < 1e-12);

  // Define a spacelike four-vector
  ml4particlephysics::FourVector spacelike{1.0, 2.0, 0.0, 0.0};

  // Check that calculating its mass throws a domain error.
  bool exception_thrown = false;
  try{
    spacelike.mass();
  }
  catch (const std::domain_error &){
    exception_thrown = true;
  }
  assert(exception_thrown);

  // Test transverse momentum.
  ml4particlephysics::FourVector p_transverse{10.0, 3.0, 4.0, 0.0};
  
  // Expected transverse momentum: sqrt(9+16)=5.
  assert(p_transverse.pt() == 5.0);
  
  // Changing pz should not affect transverse momentum.
  ml4particlephysics::FourVector p_longitudinal{10.0, 3.0, 4.0, 6.0};
  assert(p_longitudinal.pt() == 5.0);

  // Test azimuthal angles in all four quadrants.
  const double tolerance = 1e-12;
  
  // Quadrant I px > 0, py > 0.
  ml4particlephysics::FourVector p1{10.0, 3.0, 4.0, 0.0};
  assert(std::abs(p1.phi() - 0.9272952180016122) < tolerance);

  // Quadrant II: px < 0, py > 0.
  ml4particlephysics::FourVector p2{10.0, -3.0, 4.0, 0.0};
  assert(std::abs(p2.phi() - 2.214297435588181) < tolerance);

  // Quadrant III: px < 0, py < 0.
  ml4particlephysics::FourVector p3{10.0, -3.0, -4.0, 0.0};
  assert(std::abs(p3.phi() + 2.214297435588181) < tolerance);

  // Quadrant IV: px > 0, py < 0.
  ml4particlephysics::FourVector p4{10.0, 3.0, -4.0, 0.0};
  assert(std::abs(p4.phi() + 0.9272952180016122) < tolerance);
 
  // Test pseudorapidity.
  const double eta_tolerance = 1e-12;
  
  // Positive pseudorapidity: px = 3, py=4, pz=5.
  ml4particlephysics::FourVector eta_positive{10.0, 3.0, 4.0, 5.0};
  
  // Expected eta = asinh(1) = ln(1+sqrt(2)).
  double expected_eta = std::log(1.0 + std::sqrt(2.0));
  assert(std::abs(eta_positive.eta() - expected_eta) < eta_tolerance);

  // Negative pseudorapidity: reverse the z-momentum.
  ml4particlephysics::FourVector eta_negative{10.0, 3.0, 4.0, -5.0};
  assert(std::abs(eta_negative.eta() + expected_eta) < eta_tolerance);

  // Zero pseudorapidity: momentum entirely in the transverse plane.
  ml4particlephysics::FourVector eta_zero{10.0, 3.0, 4.0, 0.0};
  assert(eta_zero.eta() == 0.0);

  // Infinite pseudorapidity: momentum along the z-axis.
  ml4particlephysics::FourVector eta_forward{10.0, 0.0, 0.0, 5.0};
  ml4particlephysics::FourVector eta_backward{10.0, 0.0, 0.0, -5.0};
  assert(std::isinf(eta_forward.eta()) && eta_forward.eta() > 0.0);
  assert(std::isinf(eta_backward.eta()) && eta_backward.eta() < 0.0);

  // Undefined pseudorapidity: zero spatial momentum.
  ml4particlephysics::FourVector eta_undefined{10.0, 0.0, 0.0, 0.0};
  bool eta_exception_thrown = false;
  try {
      eta_undefined.eta();
  }
  catch (const std::domain_error&) {
      eta_exception_thrown = true;
  }
  assert(eta_exception_thrown);

  // Test rapidity
  const double rapidity_tolerance = 1e-12;
  
  // Positive rapidity: E=10, pz=5
  ml4particlephysics::FourVector y_positive{10.0, 3.0, 4.0, 5.0};
  double expected_y = 0.5 * std::log(3.0);
  assert(std::abs(y_positive.rapidity()-expected_y)< rapidity_tolerance);

  // Negative rapidity: reverse the z-momentum.
  ml4particlephysics::FourVector y_negative{10.0, 3.0, 4.0, -5.0};
  assert(std::abs(y_negative.rapidity()+expected_y)< rapidity_tolerance);

  // Zero rapidity: pz=0.
  ml4particlephysics::FourVector y_zero{10.0, 3.0, 4.0, 0.0};
  assert(y_zero.rapidity() == 0.0);

  // Infinite rapidity: E = |pz|
  ml4particlephysics::FourVector y_forward{10.0, 0.0, 0.0, 10.0};
  ml4particlephysics::FourVector y_backward{10.0, 0.0, 0.0, -10.0};
  assert(std::isinf(y_forward.rapidity()) && y_forward.rapidity()>0.0);
  assert(std::isinf(y_backward.rapidity()) && y_backward.rapidity()<0.0);

  // Invalid rapidity: |pz| > E.
  ml4particlephysics::FourVector y_invalid{4.0, 0.0, 0.0, 5.0};
  bool rapidity_exception_thrown = false;
  try{
    y_invalid.rapidity();
  }
  catch (const std::domain_error&){
    rapidity_exception_thrown = true;
  }
  assert(rapidity_exception_thrown);

  // Test the Minkowski dot product.
  ml4particlephysics::FourVector dot_p{10.0, 3.0, 4.0, 0.0};
  ml4particlephysics::FourVector dot_q{8.0, 1.0, 2.0, 3.0};

  // Expected: 10*8 - 3*1 - 4*2 - 0*3 = 69.
  assert(dot_p.dot(dot_q) == 69.0);

  // The Minkowski dot product is symmetric.
  assert(dot_p.dot(dot_q) == dot_q.dot(dot_p));

  // The dot product of a four-vector with itself is its mass squared.
  assert(dot_p.dot(dot_p) == dot_p.mass_squared());
  assert(dot_q.dot(dot_q) == dot_q.mass_squared());

  // Test four-vector addition.
  ml4particlephysics::FourVector add_p{10.0, 3.0, 4.0, 0.0};
  ml4particlephysics::FourVector add_q{8.0, 1.0, 2.0, 3.0};

  // Add the four-vectors.
  auto sum = add_p + add_q;

  // Verify the resulting components.
  assert(sum.energy == 18.0);
  assert(sum.px == 4.0);
  assert(sum.py == 6.0);
  assert(sum.pz == 3.0);

  // Verify that addition is commutative.
  auto reverse_sum = add_q + add_p;
  assert(reverse_sum.energy == sum.energy);
  assert(reverse_sum.px == sum.px);
  assert(reverse_sum.py == sum.py);
  assert(reverse_sum.pz == sum.pz);

  // Verify that the original vectors remain unchanged.
  assert(add_p.energy == 10.0);
  assert(add_p.px == 3.0);
  assert(add_p.py == 4.0);
  assert(add_p.pz == 0.0);
  assert(add_q.energy == 8.0);
  assert(add_q.px == 1.0);
  assert(add_q.py == 2.0);
  assert(add_q.pz == 3.0);

  // Test four-vector subtraction.
  ml4particlephysics::FourVector sub_p{10.0, 3.0, 4.0, 0.0};
  ml4particlephysics::FourVector sub_q{8.0, 1.0, 2.0, 3.0};

  // Subtract the four-vectors.
  auto difference = sub_p - sub_q;

  // Verify the resulting components.
  assert(difference.energy == 2.0);
  assert(difference.px == 2.0);
  assert(difference.py == 2.0);
  assert(difference.pz == -3.0);

  // Verify that reversing the order reverses the signs.
  auto reverse_difference = sub_q - sub_p;
  assert(reverse_difference.energy == -2.0);
  assert(reverse_difference.px == -2.0);
  assert(reverse_difference.py == -2.0);
  assert(reverse_difference.pz == 3.0);

  // Verify that subtracting a vector from itself gives zero.
  auto zero = sub_p - sub_p;
  assert(zero.energy == 0.0);
  assert(zero.px == 0.0);
  assert(zero.py == 0.0);
  assert(zero.pz == 0.0);

  // Verify that the original vectors remain unchanged.
  assert(sub_p.energy == 10.0);
  assert(sub_p.px == 3.0);
  assert(sub_p.py == 4.0);
  assert(sub_p.pz == 0.0);
  assert(sub_q.energy == 8.0);
  assert(sub_q.px == 1.0);
  assert(sub_q.py == 2.0);
  assert(sub_q.pz == 3.0);

  // Test scalar multiplication.
  ml4particlephysics::FourVector scalar_p{10.0, 3.0, 4.0, 0.0};

  // Multiply by a positive scalar.
  auto doubled = scalar_p * 2.0;
  assert(doubled.energy == 20.0);
  assert(doubled.px == 6.0);
  assert(doubled.py == 8.0);
  assert(doubled.pz == 0.0);

  // Multiply by a negative scalar.
  auto negated = scalar_p * -1.0;
  assert(negated.energy == -10.0);
  assert(negated.px == -3.0);
  assert(negated.py == -4.0);
  assert(negated.pz == 0.0);

  // Multiply by zero.
  auto zero_scaled = scalar_p * 0.0;
  assert(zero_scaled.energy == 0.0);
  assert(zero_scaled.px == 0.0);
  assert(zero_scaled.py == 0.0);
  assert(zero_scaled.pz == 0.0);

  // Verify that invariant mass squared scales quadratically.
  assert(doubled.mass_squared() == 4.0 * scalar_p.mass_squared());

  // Verify that the original vector remains unchanged.
  assert(scalar_p.energy == 10.0);
  assert(scalar_p.px == 3.0);
  assert(scalar_p.py == 4.0);
  assert(scalar_p.pz == 0.0);

  // Test left-hand scalar multiplication.
  ml4particlephysics::FourVector left_p{10.0, 3.0, 4.0, 0.0};

  // Multiply with the scalar on the left.
  auto left_doubled = 2.0 * left_p;
  assert(left_doubled.energy == 20.0);
  assert(left_doubled.px == 6.0);
  assert(left_doubled.py == 8.0);
  assert(left_doubled.pz == 0.0);

  // Verify both multiplication orders produce identical results.
  auto right_doubled = left_p * 2.0;
  assert(left_doubled.energy == right_doubled.energy);
  assert(left_doubled.px == right_doubled.px);
  assert(left_doubled.py == right_doubled.py);
  assert(left_doubled.pz == right_doubled.pz);

  // Test a negative scalar.
  auto left_negated = -1.0 * left_p;
  assert(left_negated.energy == -10.0);
  assert(left_negated.px == -3.0);
  assert(left_negated.py == -4.0);
  assert(left_negated.pz == 0.0);

  // Test multiplication by zero.
  auto left_zero = 0.0 * left_p;
  assert(left_zero.energy == 0.0);
  assert(left_zero.px == 0.0);
  assert(left_zero.py == 0.0);
  assert(left_zero.pz == 0.0);

  // Verify the original vector remains unchanged.
  assert(left_p.energy == 10.0);
  assert(left_p.px == 3.0);
  assert(left_p.py == 4.0);
  assert(left_p.pz == 0.0);

  // Test scalar division.
  ml4particlephysics::FourVector div_p{10.0, 3.0, 4.0, 0.0};

  // Divide by a positive scalar.
  auto half = div_p / 2.0;
  assert(half.energy == 5.0);
  assert(half.px == 1.5);
  assert(half.py == 2.0);
  assert(half.pz == 0.0);

  // Divide by a negative scalar.
  auto negative_half = div_p / -2.0;
  assert(negative_half.energy == -5.0);
  assert(negative_half.px == -1.5);
  assert(negative_half.py == -2.0);
  assert(negative_half.pz == 0.0);

  // Verify that multiplication reverses division.
  auto recovered = half * 2.0;
  assert(recovered.energy == div_p.energy);
  assert(recovered.px == div_p.px);
  assert(recovered.py == div_p.py);
  assert(recovered.pz == div_p.pz);

  // Division by zero should throw a domain error.
  bool division_exception_thrown = false;
  try {
    div_p / 0.0;
  }
  catch (const std::domain_error&) {
    division_exception_thrown = true;
  }
  assert(division_exception_thrown);

  // Verify that the original four-vector remains unchanged.
  assert(div_p.energy == 10.0);
  assert(div_p.px == 3.0);
  assert(div_p.py == 4.0);
  assert(div_p.pz == 0.0);

  // Test compound addition.
  ml4particlephysics::FourVector accum_p{10.0, 3.0, 4.0, 0.0};
  ml4particlephysics::FourVector accum_q{8.0, 1.0, 2.0, 3.0};

  // Add q to p in place.
  accum_p += accum_q;

  // Verify that p was modified correctly.
  assert(accum_p.energy == 18.0);
  assert(accum_p.px == 4.0);
  assert(accum_p.py == 6.0);
  assert(accum_p.pz == 3.0);

  // Verify that q remains unchanged.
  assert(accum_q.energy == 8.0);
  assert(accum_q.px == 1.0);
  assert(accum_q.py == 2.0);
  assert(accum_q.pz == 3.0);

  // Verify that += returns a reference to the modified object.
  ml4particlephysics::FourVector& result = (accum_p += accum_q);

  assert(&result == &accum_p);

  // Verify that the second addition was performed.
  assert(accum_p.energy == 26.0);
  assert(accum_p.px == 5.0);
  assert(accum_p.py == 8.0);
  assert(accum_p.pz == 6.0);

  // Test compound subtraction.
  ml4particlephysics::FourVector compound_p{10.0, 3.0, 4.0, 0.0};
  ml4particlephysics::FourVector compound_q{8.0, 1.0, 2.0, 3.0};

  auto& subtraction_result = (compound_p -= compound_q);
  assert(compound_p.energy == 2.0);
  assert(compound_p.px == 2.0);
  assert(compound_p.py == 2.0);
  assert(compound_p.pz == -3.0);

  // Verify that -= returns a reference to the original object.
  assert(&subtraction_result == &compound_p);

  // Verify that the other vector remains unchanged.
  assert(compound_q.energy == 8.0);
  assert(compound_q.px == 1.0);
  assert(compound_q.py == 2.0);
  assert(compound_q.pz == 3.0);

  // Test compound scalar multiplication.
  auto& multiplication_result = (compound_p *= 2.0);
  assert(compound_p.energy == 4.0);
  assert(compound_p.px == 4.0);
  assert(compound_p.py == 4.0);
  assert(compound_p.pz == -6.0);
  assert(&multiplication_result == &compound_p);

  // Test compound multiplication by a negative scalar.
  compound_p *= -1.0;
  assert(compound_p.energy == -4.0);
  assert(compound_p.px == -4.0);
  assert(compound_p.py == -4.0);
  assert(compound_p.pz == 6.0);

  // Test compound scalar division.
  auto& division_result = (compound_p /= -2.0);
  assert(compound_p.energy == 2.0);
  assert(compound_p.px == 2.0);
  assert(compound_p.py == 2.0);
  assert(compound_p.pz == -3.0);
  assert(&division_result == &compound_p);

  // Verify division by zero throws an exception.
  bool compound_division_exception = false;
  try {
      compound_p /= 0.0;
  }
  catch (const std::domain_error&) {
      compound_division_exception = true;
  }
  assert(compound_division_exception);

  // Verify that division by zero did not modify the vector.
  assert(compound_p.energy == 2.0);
  assert(compound_p.px == 2.0);
  assert(compound_p.py == 2.0);
  assert(compound_p.pz == -3.0);

  // Test multiplication by zero.
  compound_p *= 0.0;
  assert(compound_p.energy == 0.0);
  assert(compound_p.px == 0.0);
  assert(compound_p.py == 0.0);
  assert(compound_p.pz == 0.0);

  // Test Lorentz boosts.
  const double boost_tolerance = 1e-10;

  // Particle initially at rest with mass 10 GeV.
  ml4particlephysics::FourVector boost_rest{10.0, 0.0, 0.0, 0.0};

  // Boost along the x-axis with beta = 0.6.
  auto boosted_x = boost_rest.boost_x(0.6);
  assert(std::abs(boosted_x.energy - 12.5) < boost_tolerance);
  assert(std::abs(boosted_x.px - 7.5) < boost_tolerance);
  assert(boosted_x.py == 0.0);
  assert(boosted_x.pz == 0.0);

  // Boost along the y-axis.
  auto boosted_y = boost_rest.boost_y(0.6);
  assert(std::abs(boosted_y.energy - 12.5) < boost_tolerance);
  assert(boosted_y.px == 0.0);
  assert(std::abs(boosted_y.py - 7.5) < boost_tolerance);
  assert(boosted_y.pz == 0.0);

  // Boost along the z-axis.
  auto boosted_z = boost_rest.boost_z(0.6);
  assert(std::abs(boosted_z.energy - 12.5) < boost_tolerance);
  assert(boosted_z.px == 0.0);
  assert(boosted_z.py == 0.0);
  assert(std::abs(boosted_z.pz - 7.5) < boost_tolerance);

  // Verify invariant mass conservation.
  assert(std::abs(boosted_x.mass_squared() - 100.0) < boost_tolerance);
  assert(std::abs(boosted_y.mass_squared() - 100.0) < boost_tolerance);
  assert(std::abs(boosted_z.mass_squared() - 100.0) < boost_tolerance);

  // Test a general boost with beta = (0.3, 0.4, 0).
  auto boosted_general = boost_rest.boost(0.3, 0.4, 0.0);
  const double expected_energy = 10.0 / std::sqrt(0.75);
  assert(std::abs(boosted_general.energy - expected_energy) < boost_tolerance);
  assert(std::abs(boosted_general.px - 0.3 * expected_energy) < boost_tolerance);
  assert(std::abs(boosted_general.py - 0.4 * expected_energy) < boost_tolerance);
  assert(boosted_general.pz == 0.0);

  // Verify invariant mass conservation for the general boost.
  assert(std::abs(boosted_general.mass_squared() - 100.0) < boost_tolerance);

  // Test the inverse Lorentz transformation.
  ml4particlephysics::FourVector boost_original{10.0, 3.0, 4.0, 5.0};
  auto boost_forward = boost_original.boost(0.2, -0.3, 0.4);
  auto boost_recovered = boost_forward.boost(-0.2, 0.3, -0.4);
  assert(std::abs(boost_recovered.energy - boost_original.energy) < boost_tolerance);
  assert(std::abs(boost_recovered.px - boost_original.px) < boost_tolerance);
  assert(std::abs(boost_recovered.py - boost_original.py) < boost_tolerance);
  assert(std::abs(boost_recovered.pz - boost_original.pz) < boost_tolerance);

  // Verify axis-specific and general boosts agree.
  auto x_difference = boost_original.boost_x(0.2) - boost_original.boost(0.2, 0.0, 0.0);
  auto y_difference = boost_original.boost_y(0.2) - boost_original.boost(0.0, 0.2, 0.0);
  auto z_difference = boost_original.boost_z(0.2) - boost_original.boost(0.0, 0.0, 0.2);
  assert(std::abs(x_difference.energy) < boost_tolerance);
  assert(x_difference.momentum() < boost_tolerance);
  assert(std::abs(y_difference.energy) < boost_tolerance);
  assert(y_difference.momentum() < boost_tolerance);
  assert(std::abs(z_difference.energy) < boost_tolerance);
  assert(z_difference.momentum() < boost_tolerance);

  // A zero boost should leave the four-vector unchanged.
  auto boost_identity = boost_original.boost(0.0, 0.0, 0.0);
  assert(boost_identity.energy == boost_original.energy);
  assert(boost_identity.px == boost_original.px);
  assert(boost_identity.py == boost_original.py);
  assert(boost_identity.pz == boost_original.pz);

  // An invalid boost velocity should throw a domain error.
  bool boost_exception_thrown = false;
  try {
      boost_original.boost(0.8, 0.8, 0.0);
  }
  catch (const std::domain_error&) {
      boost_exception_thrown = true;
  }
  assert(boost_exception_thrown);

  return 0;
}

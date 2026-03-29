from py_ecc.bn128 import G1, G2, multiply, add, eq
from q1 import generate_point_vector, inner_product_poly_coeffs_point_vector

# Test generate_point_vector with G1
discrete_log = 5
pv = generate_point_vector(discrete_log, G1)

assert len(pv) == 3, f"Expected 3 elements, got {len(pv)}"
assert eq(pv[0], G1), "pv[0] should be G1"
assert eq(pv[1], multiply(G1, 5)), "pv[1] should be 5*G1"
assert eq(pv[2], multiply(G1, 25)), "pv[2] should be 25*G1"
print("generate_point_vector G1 -- PASS")

# Test generate_point_vector with G2
pv2 = generate_point_vector(discrete_log, G2)

assert len(pv2) == 3, f"Expected 3 elements, got {len(pv2)}"
assert eq(pv2[0], G2), "pv2[0] should be G2"
assert eq(pv2[1], multiply(G2, 5)), "pv2[1] should be 5*G2"
assert eq(pv2[2], multiply(G2, 25)), "pv2[2] should be 25*G2"
print("generate_point_vector G2 -- PASS")

# Test inner_product_poly_coeffs_point_vector
# poly p(x) = 2 + 3x + 7x^2, point_vector = [G1, 5*G1, 25*G1]
# result should be 2*G1 + 3*(5*G1) + 7*(25*G1) = (2 + 15 + 175)*G1 = 192*G1
poly_coeffs = [2, 3, 7]
result = inner_product_poly_coeffs_point_vector(poly_coeffs, pv)
expected = multiply(G1, 192)

assert eq(result, expected), "Inner product result does not match expected"
print("inner_product_poly_coeffs_point_vector -- PASS")

print("\nAll tests passed!")

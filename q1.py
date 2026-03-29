from functools import reduce
from py_ecc.bn128 import multiply, add

def generate_point_vector(discrete_log, G):
    # return [G, xG, x^2g,...]
    # should work for both G1 and G2
    n = globals().get('number_of_constraints', globals().get('number_of_equations', 3))
    result = []
    power = 1

    for _ in range(n):
        result.append(multiply(G, power))
        power *= discrete_log

    return result


def inner_product_poly_coeffs_point_vector(poly_coeffs, point_vector):
    # returns the inner product of the polynomial coefficients
    # and the vector of points. The result is a single point
    return reduce(add, map(lambda c, p: multiply(p, c), poly_coeffs, point_vector))

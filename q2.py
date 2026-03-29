import numpy as np
import galois
import secrets
from functools import reduce
from py_ecc.bn128 import G1, G2, multiply, add, pairing, curve_order

GF = galois.GF(curve_order, primitive_element=5, verify=False)


class EllipticCurveQAP:

    def __init__(self, A, B, C, witness, tau=None):
        self.num_constraints = A.shape[0]
        self.num_variables = A.shape[1]

        # Convert to GF(curve_order)
        self.A_gf = GF(np.array(A) % curve_order)
        self.B_gf = GF(np.array(B) % curve_order)
        self.C_gf = GF(np.array(C) % curve_order)
        self.w_gf = GF(np.array(witness) % curve_order)

        # Evaluation points: 1, 2, ..., n
        self.xs = GF(np.arange(1, self.num_constraints + 1))

        # Tau for trusted setup
        self.tau = tau if tau is not None else secrets.randbelow(curve_order - 1) + 1

    # -- Q1 functions as methods --

    def generate_point_vector(self, discrete_log, G, n=None):
        # return [G, xG, x^2G, ..., x^(n-1)G]
        # works for both G1 and G2
        if n is None:
            n = self.num_constraints
        result = []
        tau_power = 1  # tau^0, tau^1, tau^2, ...
        for _ in range(n):
            result.append(multiply(G, tau_power % curve_order))
            tau_power = (tau_power * discrete_log) % curve_order
        return result

    def inner_product_poly_coeffs_point_vector(self, poly_coeffs, point_vector):
        # returns the inner product of the polynomial coefficients
        # and the vector of points. The result is a single point
        return reduce(add, map(lambda c, p: multiply(p, int(c) % curve_order), poly_coeffs, point_vector))

    def combine_with_witness(self, polys):
        """Multiply each column polynomial by its witness element and sum them"""
        result = polys[0] * self.w_gf[0]
        for i in range(1, len(polys)):
            result = result + polys[i] * self.w_gf[i]
        return result

    # -- QAP transformation --

    def r1cs_to_qap(self):
        """Transform R1CS matrices to QAP polynomials U, V, W, H, T"""
        # Lagrange interpolation for each column
        A_polys = [galois.lagrange_poly(self.xs, self.A_gf[:, i]) for i in range(self.num_variables)]
        B_polys = [galois.lagrange_poly(self.xs, self.B_gf[:, i]) for i in range(self.num_variables)]
        C_polys = [galois.lagrange_poly(self.xs, self.C_gf[:, i]) for i in range(self.num_variables)]

        # Combine with witness
        U = self.combine_with_witness(A_polys)
        V = self.combine_with_witness(B_polys)
        W = self.combine_with_witness(C_polys)

        # Vanishing polynomial T(x) = (x-1)(x-2)...(x-n)
        T = galois.Poly([1, -self.xs[0]], field=GF)
        for i in range(1, self.num_constraints):
            T *= galois.Poly([1, -self.xs[i]], field=GF)

        # H(x) = (U*V - W) / T
        H = (U * V - W) // T
        assert (U * V - W) % T == 0, "QAP not satisfied: remainder is non-zero"

        return U, V, W, H, T

    def get_ascending_coeffs(self, poly, length):
        """Reverse galois Poly coeffs from descending [a2,a1,a0] to ascending [a0,a1,a2]
        so they align with the point vector [G, tG, t^2G] for the inner product."""
        coeffs = [int(c) for c in reversed(poly.coeffs)]
        while len(coeffs) < length:
            coeffs.append(0)
        return coeffs

    def generate_ht_point_vector(self, T):
        """Generate Upsilon Y = [t(tau)*G1, tau*t(tau)*G1, ..., tau^(n-2)*t(tau)*G1]
        t(tau) is the vanishing polynomial T(x) evaluated at the secret tau,
        collapsing a degree-n polynomial into a single scalar. This scalar is
        baked into each Upsilon element, so the inner product with H's coefficients
        gives h(tau)*t(tau)*G1 without needing a degree 2n-2 point vector."""
        t_at_tau = int(T(GF(self.tau)))  # T(x) evaluated at tau -> single scalar
        n_h = self.num_constraints - 1  # H has degree n-2 -> n-1 coefficients
        result = []
        tau_power = 1  # tau^0, tau^1, tau^2, ...
        for _ in range(n_h):
            scalar = (tau_power * t_at_tau) % curve_order
            result.append(multiply(G1, scalar))
            tau_power = (tau_power * self.tau) % curve_order
        return result

    # -- Prover and Verifier --

    def prove(self):
        """Prover: R1CS -> QAP -> encrypted evaluation -> [A]1, [B]2, [C]1"""
        U, V, W, H, T = self.r1cs_to_qap()

        n = self.num_constraints

        # Get coefficients in ascending order
        U_coeffs = self.get_ascending_coeffs(U, n)
        V_coeffs = self.get_ascending_coeffs(V, n)
        W_coeffs = self.get_ascending_coeffs(W, n)
        H_coeffs = self.get_ascending_coeffs(H, n - 1)

        # Generate SRS point vectors
        pv_g1 = self.generate_point_vector(self.tau, G1, n)
        pv_g2 = self.generate_point_vector(self.tau, G2, n)
        ht_pv = self.generate_ht_point_vector(T)

        # Encrypted evaluations
        A_1 = self.inner_product_poly_coeffs_point_vector(U_coeffs, pv_g1)    # eval(U) = [A]1
        B_2 = self.inner_product_poly_coeffs_point_vector(V_coeffs, pv_g2)    # eval(V) = [B]2
        C_prime_1 = self.inner_product_poly_coeffs_point_vector(W_coeffs, pv_g1)  # eval(W) = [C']1
        HT_1 = self.inner_product_poly_coeffs_point_vector(H_coeffs, ht_pv)   # eval(HT) = [HT]1

        # [C] = [C']1 + [HT]1
        C_1 = add(C_prime_1, HT_1)

        return A_1, B_2, C_1

    def verify(self, A_1, B_2, C_1):
        """Verifier: pairing([A]1, [B]2) - pairing([C]1, G2) == 0"""
        lhs = pairing(B_2, A_1)
        rhs = pairing(G2, C_1)
        return lhs == rhs

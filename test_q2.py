import numpy as np
from q2 import EllipticCurveQAP

# R1CS from https://rareskills.io/post/r1cs-to-qap
# out = 3x^2*y + 5xy - x - 2y + 3
A = np.array([
    [0, 0, 3, 0, 0, 0],
    [0, 0, 0, 0, 1, 0],
    [0, 0, 1, 0, 0, 0]
])

B = np.array([
    [0, 0, 1, 0, 0, 0],
    [0, 0, 0, 1, 0, 0],
    [0, 0, 0, 5, 0, 0]
])

C = np.array([
    [0, 0, 0, 0, 1, 0],
    [0, 0, 0, 0, 0, 1],
    [-3, 1, 1, 2, 0, -1]
])

# Pick values for x and y
x_val = 100
y_val = 100

# Compute witness
v1 = 3 * x_val * x_val
v2 = v1 * y_val
out = 3 * x_val * x_val * y_val + 5 * x_val * y_val - x_val - 2 * y_val + 3
witness = [1, out, x_val, y_val, v1, v2]

print(f"Witness: {witness}")
print(f"out = {out}")

# Create QAP and run prover
qap = EllipticCurveQAP(A, B, C, witness)
print("\nRunning prover...")
A_1, B_2, C_1 = qap.prove()
print("Proof generated!")

# Run verifier
print("\nRunning verifier...")
result = qap.verify(A_1, B_2, C_1)
print(f"pairing([A]1, [B]2) - pairing([C]1, G2) == 0: {result}")
assert result, "Pairing verification failed!"
print("PASS")

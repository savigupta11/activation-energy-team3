
import numpy as np

# ==========================================
# PART 2: THEORETICAL CALCULATION
# TEAM 3: TAILED TRICYCLIC POLYMER
# ==========================================

# STEP 1: Define the graph

V = 7

edges = [(1, 2), (1, 2), (2, 3), (3, 4), (4, 5),
         (5, 7), (7, 3), (4, 6), (6, 7)]

E = len(edges)

print("Number of vertices:", V)
print("Number of edges:", E)


# STEP 2: Construct adjacency matrix

A = np.zeros((V, V))

for i, j in edges:
    A[i-1, j-1] += 1
    A[j-1, i-1] += 1

print("\nAdjacency Matrix:")
print(A)


# STEP 3: Calculate vertex degrees

degrees = np.sum(A, axis=1)

print("\nVertex Degrees:")
for i, degree in enumerate(degrees):
    print(f"Vertex {i+1}: {int(degree)}")


# STEP 4: Construct normalized Laplacian

D_inv_sqrt = np.diag(1 / np.sqrt(degrees))

L = np.eye(V) - D_inv_sqrt @ A @ D_inv_sqrt

print("\nNormalized Laplacian Matrix:")
print(L)


# STEP 5: Calculate eigenvalues

eigenvalues = np.linalg.eigvalsh(L)

print("\nEigenvalues:")
print(eigenvalues)


# STEP 6: Calculate trace of pseudoinverse

# Ignore zero eigenvalue
nonzero_eigenvalues = eigenvalues[eigenvalues > 1e-10]

trace_L_plus = np.sum(1 / nonzero_eigenvalues)

print("\nTrace of L+ =", trace_L_plus)


# STEP 7: Calculate independent loops

loops = E - V + 1

print("\nNumber of independent loops:", loops)


# STEP 8: Calculate theoretical contraction factor

g = (3 / (E**2)) * (trace_L_plus + loops / 3 - 1 / 6)

print("\n================================")
print("FINAL THEORETICAL RESULT")
print("================================")

print("Theoretical contraction factor g =", g)

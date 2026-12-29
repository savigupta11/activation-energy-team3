from math import sin, cos, sqrt, pi

def write(name, pos, bonds):
    with open(name, "w") as f:
        f.write(f"LAMMPS data\n\n{len(pos)} atoms\n{len(bonds)} bonds\n1 atom types\n1 bond types\n\n")
        for d in "xyz":
            f.write(f"-100 100 {d}lo {d}hi\n")
        f.write("\nMasses\n\n1 1.0\n\nAtoms # bond\n\n")
        for i, p in enumerate(pos, 1):
            f.write(f"{i} 1 1 {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}\n")
        f.write("\nBonds\n\n")
        for i, (a, b) in enumerate(bonds, 1):
            f.write(f"{i} 1 {a} {b}\n")

# vertex positions in units of one edge length
V = {1:(-2,0,0), 2:(-1.35,0,0), 3:(-.35,0,0), 4:(.25,.6,0),
     5:(.85,0,0), 6:(.25,0,0), 7:(.25,-.6,0)}
# edge: (start, end, direction the arc bulges)
E = [(1,2,(0,1,0)), (1,2,(0,-1,0)), (2,3,(0,0,0)), (3,4,(-1,1,0)),
     (4,5,(1,1,0)), (5,7,(1,-1,0)), (7,3,(-1,-1,0)),
     (4,6,(0,0,1)), (6,7,(0,0,-1))]

for n in (6, 12, 24):
    L = 0.97*n
    pos = [[L*x for x in V[i]] for i in range(1, 8)]
    bonds = []
    for a, b, w in E:
        A, B = V[a], V[b]
        c = sqrt(sum((B[k]-A[k])**2 for k in range(3)))
        u = [(B[k]-A[k])/c for k in range(3)]
        wl = sqrt(sum(x*x for x in w)) or 1
        w = [x/wl for x in w]
        th = R = 0
        if c < 0.999:                      # arc of length 1: sin(th)/th = c
            lo, hi = 1e-6, pi
            for _ in range(60):
                th = (lo+hi)/2
                lo, hi = (th, hi) if sin(th)/th > c else (lo, th)
            R = c/(2*sin(th))
        prev = a
        for j in range(1, n):
            t = j/n
            if th:
                phi = -th + 2*th*t
                p = [L*((A[k]+B[k])/2 + u[k]*R*sin(phi) + w[k]*R*(cos(phi)-cos(th))) for k in range(3)]
            else:
                p = [L*(A[k] + (B[k]-A[k])*t) for k in range(3)]
            pos.append(p)
            bonds.append((prev, len(pos)))
            prev = len(pos)
        bonds.append((prev, b))
    N = len(pos)
    write(f"tailed_{N}.data", pos, bonds)

    # linear chain: snake on a grid with spacing 0.97
    lin = []
    for i in range(N):
        row, col = i//10, i % 10
        if row % 2: col = 9-col
        lin.append((0.97*col, 0.97*row, 0))
    write(f"linear_{N}.data", lin, [(i, i+1) for i in range(1, N)])
    print(N, "done")

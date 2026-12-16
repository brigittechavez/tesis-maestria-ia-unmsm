"""PC-SAFT (Gross & Sadowski 2001) en PyTorch, diferenciable: cadena dura + dispersion + asociacion 2B (forma cerrada).
alphar(T [K], rho [mol/m3], m, sigma [A], eps_k [K], kappa_ab, eps_ab_k [K]) -> energia de Helmholtz residual reducida."""
import torch, math
NA = 6.02214076e23
a0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491, 97.759208784, -159.59154087, 91.297774084]
a1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629, -65.255885330, 83.318680481, -33.746922930]
a2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368]
b0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815, 26.855641363, 206.55133841, -355.60235612]
b1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648, 192.67226447, -161.82646165, -165.20769346]
b2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974, -38.804430052, 93.626774077, -29.666905585]
def alphar(T, rho, m, sigma, eps_k, kappa_ab=None, eps_ab_k=None):
    rn = rho * NA * 1e-30                                   # densidad numerica [1/A^3]
    d = sigma * (1 - 0.12 * torch.exp(-3 * eps_k / T))
    z = [math.pi / 6 * rn * m * d ** n for n in range(4)]
    z0, z1, z2, z3 = z; one = 1 - z3
    ahs = (3 * z1 * z2 / one + z2 ** 3 / (z3 * one ** 2) + (z2 ** 3 / z3 ** 2 - z0) * torch.log(one)) / z0
    ghs = 1 / one + d / 2 * 3 * z2 / one ** 2 + (d / 2) ** 2 * 2 * z2 ** 2 / one ** 3
    ahc = m * ahs - (m - 1) * torch.log(ghs)
    eta = z3; f1 = (m - 1) / m; f2 = (m - 1) / m * (m - 2) / m
    I1 = sum((a0[i] + f1 * a1[i] + f2 * a2[i]) * eta ** i for i in range(7))
    I2 = sum((b0[i] + f1 * b1[i] + f2 * b2[i]) * eta ** i for i in range(7))
    C1 = 1 / (1 + m * (8 * eta - 2 * eta ** 2) / (1 - eta) ** 4 + (1 - m) * (20 * eta - 27 * eta ** 2 + 12 * eta ** 3 - 2 * eta ** 4) / ((1 - eta) * (2 - eta)) ** 2)
    e = eps_k / T
    adisp = -2 * math.pi * rn * I1 * m ** 2 * e * sigma ** 3 - math.pi * rn * m * C1 * I2 * m ** 2 * e ** 2 * sigma ** 3
    A = ahc + adisp
    if kappa_ab is not None:
        Delta = ghs * (torch.exp(eps_ab_k / T) - 1) * sigma ** 3 * kappa_ab
        q = rn * Delta; X = 2 / (1 + torch.sqrt(1 + 4 * q))     # = (-1+sqrt(1+4q))/(2q), estable
        A = A + 2 * (torch.log(X) - X / 2 + 0.5)
    return A

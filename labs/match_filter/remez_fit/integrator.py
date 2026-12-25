"""Two free poles and two free zeros for the ideal integrator magnitude."""
import numpy as np
from numpy.polynomial import polynomial as poly
from experiment import Family, PowerVariable, _AsSos
from remez import Exchange, Extrema, Level


def Error(model, f):
    x = PowerVariable(f)
    return 10 * np.log10(poly.polyval(x, model[0]) * (np.pi*f)**2 / poly.polyval(x, model[1]))


def Sos(model):
    return _AsSos(model, Family(), 0., False)


def Candidates(f, signs, peak):
    basis = poly.polyvander(PowerVariable(f), 2)

    def Matrix(ripple):
        y = 10**(signs * ripple / 10)
        return np.c_[basis * (np.pi*f[:, None])**2, -basis * y[:, None]]

    for _, v in Level(Matrix, peak):
        model = tuple(np.split(v / v[3], 2))
        if Sos(model) is not None:
            yield model


def Design(low):
    grid = np.unique(np.r_[np.linspace(low, 1, 4097), np.geomspace(low, .2, 512)])
    nodes = np.array([low, .63*np.sqrt(low), .54, .84, .96, 1.])
    seed = next(Candidates(nodes, np.array([-1, 1, -1, 1, -1, 1]), .2))
    model = Exchange(seed, Error, Candidates, 6, grid, tol=1e-9)
    b0, b1, b2, _, a1, a2 = Sos(model)[0]
    p, q = sorted(np.roots([1, a1, a2]), reverse=True)
    return [b0, b1, b2, (1-p)/low, q]


def Main():
    lows = np.geomspace(40/768000, 40/8000, 65)
    data = np.array([Design(low) for low in lows])
    for degree in range(3):
        coeff = poly.polyfit(lows, data, degree)
        print(degree, coeff.tolist())
        worst = 0
        radius = 0
        for low in np.geomspace(lows[0], lows[-1], 513):
            b0, b1, b2, k, q = poly.polyval(low, coeff)
            p = 1-low*k
            a1, a2 = np.float32([-(p+q), p*q])
            radius = max(radius, max(abs(np.roots([1., float(a1), float(a2)]))))
            w = np.pi*np.r_[np.linspace(low, 1, 8193), np.geomspace(low, .2, 512)]
            z = np.exp(-1j*w)
            b0, b1, b2 = np.float32([b0, b1, b2])
            h = (b0+b1*z+b2*z*z)/(1+a1*z+a2*z*z)
            worst = max(worst, np.max(abs(20*np.log10(w*abs(h)))))
        print('Peak dB, pole radius:', worst, radius)


if __name__ == '__main__':
    Main()

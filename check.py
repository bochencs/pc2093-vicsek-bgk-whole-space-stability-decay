"""Check diffusion and both first-order projector terms on symmetric cubatures."""

from itertools import product

import numpy as np


rng = np.random.default_rng(2093)
cases = 0
largest_scaled_errors = np.zeros(2)
for d in (2, 3, 5):
    # The cube and coordinate axes together integrate degree-four polynomials.
    cube = np.array(list(product((-1, 1), repeat=d))) / np.sqrt(d)
    sphere = np.vstack((cube, np.eye(d), -np.eye(d)))
    weights = np.r_[np.full(2**d, d / ((d + 2) * 2**d)),
                    np.full(2*d, 1 / (d * (d + 2)))]
    constant = np.sqrt(weights)
    velocities = sphere * constant[:, None]
    density_projector = np.outer(constant, constant)
    for direction in (np.eye(d)[0], rng.normal(size=d)):
        direction /= np.linalg.norm(direction)
        transport = np.diag(sphere @ direction)
        for ratio in (.01, .4, .95):
            rho = d * ratio
            alpha = 1 - ratio
            collision = density_projector + rho * velocities @ velocities.T - np.eye(len(weights))
            errors = []
            for eta in (.08, .04, .02):
                z = eta * alpha
                values, vectors = np.linalg.eig(collision - 1j * z * transport)
                i = np.argmin(abs(values))
                projector = np.outer(vectors[:, i], np.linalg.inv(vectors)[i, :])
                linear = -1j * eta * (transport @ density_projector + density_projector @ transport)
                errors.append([abs(values[i] / (-z*z / (d-rho)) - 1),
                               np.linalg.norm(projector - density_projector - linear)])
                largest_scaled_errors = np.maximum(largest_scaled_errors, np.array(errors[-1]) / eta**2)
                cases += 1
            # Absolute remainder scales quadratically even for a vanishing fourth-order coefficient.
            errors = np.array(errors)
            assert np.all(errors[1:] <= .27 * errors[:-1] + 1e-8)
assert np.all(largest_scaled_errors < 3)
print(f"{cases} cases, max scaled eigenvalue and projector errors {largest_scaled_errors}")

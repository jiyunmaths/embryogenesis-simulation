"""Research-only consistent-P1 discretization of surface and rim drag."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from embryo.rim_line_friction import LineFrictionDoublet


class ConsistentMetricDoublet(LineFrictionDoublet):
    def metric_weights(self, vertices):
        raise NotImplementedError('consistent metric is a matrix; use metric_matrix')

    def metric_parts(self, vertices):
        x = self._vertices(vertices)
        faces = self.physical_faces
        tri = x[faces]
        areas = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) / 2
        edges = self._edge_faces[0]
        lengths = np.linalg.norm(x[edges[:, 1]] - x[edges[:, 0]], axis=1)
        if np.any(areas <= 0) or np.any(lengths <= 0) or not np.isfinite(areas).all() or not np.isfinite(lengths).all():
            raise FloatingPointError('degenerate or non-finite surface or rim')
        def assemble(connect, measures, local):
            m = len(connect[0]); rows = np.repeat(connect, m, axis=1).ravel()
            cols = np.tile(connect, (1, m)).ravel()
            data = (measures[:, None, None] * local[None, :, :]).ravel()
            return coo_matrix((data, (rows, cols)), shape=(len(x), len(x))).tocsc()
        surface = assemble(faces, areas, (np.ones((3, 3)) + np.eye(3)) / 12)
        line = assemble(edges, lengths, (np.ones((2, 2)) + np.eye(2)) / 6)
        return surface, line

    def metric_matrix(self, vertices):
        surface, line = self.metric_parts(vertices)
        return surface + self.friction_length * line

    def velocity(self, vertices):
        x = self._vertices(vertices)
        energy, gradient = self.energy_gradient(x)
        volumes, volume_gradients = self.volumes_and_gradients(x)
        matrix = self.metric_matrix(x)
        lu = splu(matrix)
        inv_g = lu.solve(gradient)
        inv_G = np.asarray([lu.solve(g) for g in volume_gradients])
        gram = np.einsum('kij,lij->kl', volume_gradients, inv_G)
        load = np.einsum('kij,ij->k', volume_gradients, inv_g)
        multipliers = np.linalg.solve(gram, load)
        residual = gradient - np.einsum('k,kij->ij', multipliers, volume_gradients)
        velocity = -self.mobility * lu.solve(residual)
        mv = matrix @ velocity
        dissipation = float(np.sum(velocity * mv) / self.mobility)
        rms = float(np.sqrt(np.sum(velocity * mv) / matrix.sum()))
        volume_rate = np.einsum('kij,ij->k', volume_gradients, velocity)
        return velocity, dict(energy=energy, volumes=volumes, multipliers=multipliers,
            dissipation_rate=dissipation, energy_rate=float(np.sum(gradient * velocity)),
            maximum_volume_rate=float(np.max(np.abs(volume_rate))),
            maximum_speed=float(np.max(np.linalg.norm(velocity, axis=1))), rms_speed=rms,
            projected_force_rms=rms / self.mobility,
            minimum_dual_area=float(matrix.diagonal().min()),
            kkt_residual=float(np.max(np.abs(residual + mv / self.mobility))),
            gram_condition=float(np.linalg.cond(gram)))

    def retract_volumes(self, vertices):
        start = self._vertices(vertices)
        if not self.quality(start)['passed']:
            raise FloatingPointError('volume retraction starts from a mesh that fails declared quality guards')
        result = start.copy(); backtracks = 0
        for iteration in range(self.maximum_newton_iterations + 1):
            volumes, gradients = self.volumes_and_gradients(result)
            residual = volumes - self.target_volumes
            error = float(np.max(np.abs(residual) / self.target_volumes))
            if error <= self.volume_tolerance:
                return result, dict(newton_iterations=iteration, newton_backtracks=backtracks,
                    maximum_volume_relative_error=error, correction_norm=float(np.linalg.norm(result-start)),
                    maximum_vertex_correction=float(np.max(np.linalg.norm(result-start, axis=1))))
            if iteration == self.maximum_newton_iterations:
                break
            lu = splu(self.metric_matrix(result))
            inv_G = np.asarray([lu.solve(g) for g in gradients])
            gram = np.einsum('kij,lij->kl', gradients, inv_G)
            correction = -np.einsum('k,kij->ij', np.linalg.solve(gram, residual), inv_G)
            accepted = False
            for trial in range(self.maximum_newton_backtracks + 1):
                candidate = result + correction / (2 ** trial)
                if self.quality(candidate)['passed']:
                    next_volumes, _ = self.volumes_and_gradients(candidate)
                    next_error = float(np.max(np.abs(next_volumes-self.target_volumes) / self.target_volumes))
                    if next_error < error:
                        result, accepted = candidate, True; backtracks += trial
                        break
            if not accepted:
                raise FloatingPointError('volume-only Newton retraction failed bounded quality/backtracking guards')
        raise FloatingPointError('volume-only Newton retraction exceeded its iteration budget')

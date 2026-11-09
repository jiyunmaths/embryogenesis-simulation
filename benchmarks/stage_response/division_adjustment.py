"""Embryo-balanced observation offsets; no kinetic parameters or fate labels."""
from fractions import Fraction
import numpy as np
from division_forecast import balanced_score


def weighted_median(values, weights):
    values = np.asarray(values, dtype=float)
    weights = [Fraction(w) for w in weights]
    if values.ndim != 1 or not len(values) or len(values) != len(weights):
        raise ValueError('Invalid weighted sample')
    if not np.isfinite(values).all() or any(w <= 0 for w in weights):
        raise ValueError('Nonfinite values or nonpositive weights')
    order = np.argsort(values, kind='stable')
    half = sum(weights) / 2
    cumulative = Fraction(0)
    for position, index in enumerate(order):
        cumulative += weights[index]
        if cumulative > half:
            return float(values[index])
        if cumulative == half:
            return float((values[index] + values[order[position + 1]]) / 2)
    raise AssertionError('No weighted median')


def relative_bins(record):
    baseline = record['baseline']
    if not np.isfinite(baseline) or baseline <= 0:
        raise ValueError('Invalid baseline')
    observed = record['observed']
    if len(observed) != 2 or any(len(d) != 2 for d in observed):
        raise ValueError('Expected two daughters and two hours')
    result = []
    for daughter in observed:
        bins = []
        for values in daughter:
            values = np.asarray(values, dtype=float)
            if values.ndim != 1 or not len(values) or not np.isfinite(values).all():
                raise ValueError('Missing or nonfinite observations')
            bins.append(values / baseline - 1)
        result.append(bins)
    return result


def fit_fold(dataset, heldout, marker):
    if len(dataset) != 4 or heldout not in dataset:
        raise ValueError('Expected four embryos including heldout')
    training = sorted(set(dataset) - {heldout})
    samples = [[], []]
    weights = [[], []]
    counts = {}
    for name in training:
        records = [e['markers'][marker] for e in dataset[name] if marker in e['markers']]
        if not records:
            raise ValueError('No training events for marker')
        counts[name] = len(records)
        for record in records:
            for daughter in relative_bins(record):
                for hour, values in enumerate(daughter):
                    samples[hour].extend(values)
                    weights[hour].extend([Fraction(1, len(training) * len(records) * 2 * len(values))] * len(values))
    offsets = [weighted_median(v, w) for v, w in zip(samples, weights)]
    loss = lambda h, delta: float(np.dot(np.asarray(weights[h], dtype=float), np.abs(np.asarray(samples[h]) - delta)))
    return dict(training_embryos=training, training_events=counts, offsets=offsets,
                observations_per_hour=[len(v) for v in samples],
                training_mae_constant=[loss(h, 0) for h in range(2)],
                training_mae_adjusted=[loss(h, d) for h, d in enumerate(offsets)])


def predict_record(record, offsets):
    relative_bins(record)  # validate all bins before scoring
    offsets = np.asarray(offsets, dtype=float)
    if offsets.shape != (2,) or not np.isfinite(offsets).all():
        raise ValueError('Expected two finite offsets')
    baseline = record['baseline']
    predictions = [[np.full(len(values), baseline * (1 + offsets[h])) for h, values in enumerate(d)]
                   for d in record['observed']]
    residuals = [[(p - y) / baseline for p, y in zip(pp, dd)]
                 for pp, dd in zip(predictions, record['observed'])]
    return dict(predictions=[[p.tolist() for p in pp] for pp in predictions],
                scores=balanced_score(residuals),
                nonpositive_predictions=sum(int((p <= 0).sum()) for pp in predictions for p in pp))

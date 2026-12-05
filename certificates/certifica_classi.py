"""Certificato esatto per classi di assegnazioni (interi a 64 bit)."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from verifica_esatta import tabelle


def masse_per_tabella(n, m, vettori):
    c = n - m
    righe = np.empty((n + 1, n + 1, n + 1), dtype=np.int64)
    righe[tuple(vettori[:, :3].T)] = np.arange(len(vettori))
    griglia = (m + 1) * (c + 1)
    masse = np.zeros((len(vettori), griglia), dtype=np.int64)
    y = np.array(list(tabelle(c)), dtype=np.int64).T
    control = y[0] + y[2]
    binomi = np.zeros((n + 1, n + 1), dtype=np.int64)
    for i in range(n + 1):
        for j in range(i + 1):
            binomi[i, j] = comb(i, j)
    for x in tabelle(m):
        a, b, d, e = (y[i] + x[i] for i in range(4))
        rig = righe[a, b, d]
        col = (x[0] + x[1]) * (c + 1) + control
        pesi = binomi[a, x[0]] * binomi[b, x[1]] * binomi[d, x[2]] * binomi[e, x[3]]
        # A x fissato ogni composizione del controllo contribuisce a una riga distinta.
        masse[rig, col] += pesi
    if not np.all(masse.sum(axis=1) == comb(n, m)):
        raise ValueError(f'massa non normalizzata per n={n}, m={m}')
    return masse


def disegno(n, m, blocco=512):
    c = n - m
    totale = comb(n, m)
    if comb(n, n // 2) >= 2**63:
        raise ValueError('I conteggi possono superare il limite degli interi a 64 bit')
    vettori = np.array(list(tabelle(n)), dtype=np.int64)
    if totale <= 20:
        return vettori, np.zeros(len(vettori), np.int64), np.zeros(len(vettori), np.int64), None
    masse = masse_per_tabella(n, m, vettori)

    s = np.repeat(np.arange(m + 1), c + 1)
    t = np.tile(np.arange(c + 1), m + 1)
    stime = n * (c * s - m * t)
    tau = m * c * (vettori[:, 1] - vettori[:, 2])
    bassi, alti = stime.copy(), stime.copy()
    definiti = np.zeros(stime.shape, dtype=bool)
    soglia = (totale + 19) // 20
    for i in range(0, len(vettori), blocco):
        centro = tau[i:i + blocco, None]
        frequenze = masse[i:i + blocco]
        distanze = np.abs(stime - centro)
        ordine = np.argsort(-distanze, axis=1)
        code = np.cumsum(np.take_along_axis(frequenze, ordine, axis=1), axis=1)
        soglie = np.argmax(code >= soglia, axis=1)
        raggi = distanze[np.arange(len(centro)), ordine[np.arange(len(centro)), soglie]]
        validi = (frequenze > 0) & (distanze <= raggi[:, None])
        definiti |= np.any(validi, axis=0)
        bassi = np.minimum(bassi, np.where(validi, centro, stime).min(axis=0))
        alti = np.maximum(alti, np.where(validi, centro, stime).max(axis=0))
    if not np.all(definiti):
        raise ValueError(f'estremi non definiti per n={n}, m={m}')

    b = np.maximum.accumulate(bassi.reshape(m + 1, c + 1)[:, ::-1], axis=1)[:, ::-1]
    b = np.maximum.accumulate(b, axis=0).ravel()
    a = np.minimum.accumulate(alti.reshape(m + 1, c + 1)[::-1], axis=0)[::-1]
    a = np.minimum.accumulate(a, axis=1).ravel()
    fonti = np.empty(len(vettori), dtype=np.int64)
    complete = np.empty_like(fonti)
    for i in range(0, len(vettori), blocco):
        centro = tau[i:i + blocco, None]
        frequenze = masse[i:i + blocco]
        selezione = slice(i, i + blocco)
        fonti[selezione] = np.where((b > centro) | (a < centro), frequenze, 0).sum(axis=1)
        complete[selezione] = np.where((bassi > centro) | (alti < centro), frequenze, 0).sum(axis=1)
    return vettori, fonti, complete, (bassi, alti)


def controlla(inizio, fine, nome):
    risultati = {}
    for n in range(inizio, fine + 1):
        riga, candidati = [], []
        for m in range(1, (n + 1) // 2):
            totale = comb(n, m)
            budget = totale // 20
            vettori, fonti, complete, _ = disegno(n, m)
            riga.append([m, int(fonti.max()), budget])
            for i in np.flatnonzero(fonti > budget):
                candidati.append(dict(n=n, m=m, v=vettori[i].tolist(), N=totale,
                                      fonti=int(fonti[i]), esclusi_completi=int(complete[i]),
                                      maschere_minime=budget + 1 - int(complete[i])))
        candidati.sort(key=lambda x: x['maschere_minime'])
        risultati[n] = dict(bracci=riga, candidati=candidati)
        Path(nome).write_text(json.dumps(risultati, indent=2) + '\n')
        print(n, 'candidati', len(candidati), candidati[:1], flush=True)
        if candidati:
            return


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inizio', type=int)
    parser.add_argument('fine', type=int)
    parser.add_argument('--uscita', default='certificato-classi.json')
    args = parser.parse_args()
    controlla(args.inizio, args.fine, args.uscita)

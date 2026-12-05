"""Controllo di minimalità con certificati sufficienti per l'inversione dei test."""

import argparse
import json
from math import comb
from os import link
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np

from certifica_classi import masse_per_tabella
from verifica_esatta import tabelle


BLOCCO = 512


class Estremi(NamedTuple):
    bassi: np.ndarray
    alti: np.ndarray
    definiti: np.ndarray
    testimoni: np.ndarray


def disegno(n, m):
    c = n - m
    vettori = np.array(list(tabelle(n)), dtype=np.int64)
    masse = masse_per_tabella(n, m, vettori)
    s = np.repeat(np.arange(m + 1), c + 1)
    t = np.tile(np.arange(c + 1), m + 1)
    stime = n * (c * s - m * t)
    effetti = m * c * (vettori[:, 1] - vettori[:, 2])
    return vettori, masse, stime, effetti


def raggi_massimi(masse, stime, effetti, indici, soglia):
    """Trova il raggio certificabile più grande per ciascuna tabella scelta."""
    raggi = np.empty(len(indici), dtype=np.int64)
    for inizio in range(0, len(indici), BLOCCO):
        righe = indici[inizio:inizio + BLOCCO]
        distanze = np.abs(stime - effetti[righe, None])
        ordine = np.argsort(-distanze, axis=1)
        cumulate = np.cumsum(np.take_along_axis(masse[righe], ordine, axis=1), axis=1)
        colonne = np.argmax(cumulate >= soglia, axis=1)
        locali = np.arange(len(righe))
        raggi[inizio:inizio + len(righe)] = distanze[locali, ordine[locali, colonne]]
    return raggi


def estremi_interni(masse, stime, effetti, indici, raggi, soglia):
    sentinella = np.iinfo(np.int64).max
    bassi = np.full(len(stime), sentinella, dtype=np.int64)
    alti = np.full(len(stime), -sentinella, dtype=np.int64)
    testimoni_bassi = np.full(len(stime), -1, dtype=np.int64)
    testimoni_alti = testimoni_bassi.copy()
    colonne = np.arange(len(stime))
    for inizio in range(0, len(indici), BLOCCO):
        righe = indici[inizio:inizio + BLOCCO]
        raggio = raggi[inizio:inizio + len(righe), None]
        distanza = np.abs(stime - effetti[righe, None])
        frequenze = masse[righe]
        code = np.where(distanza >= raggio, frequenze, 0).sum(axis=1)
        if np.any(raggio < 0) or np.any(code < soglia):
            raise ValueError('Raggio senza la massa di coda richiesta')
        validi = (frequenze > 0) & (distanza <= raggio)
        possibili_bassi = np.where(validi, effetti[righe, None], sentinella)
        possibili_alti = np.where(validi, effetti[righe, None], -sentinella)
        arg_bassi = possibili_bassi.argmin(axis=0)
        arg_alti = possibili_alti.argmax(axis=0)
        nuovi_bassi = possibili_bassi[arg_bassi, colonne]
        nuovi_alti = possibili_alti[arg_alti, colonne]
        migliora_bassi = nuovi_bassi < bassi
        migliora_alti = nuovi_alti > alti
        testimoni_bassi[migliora_bassi] = righe[arg_bassi[migliora_bassi]]
        testimoni_alti[migliora_alti] = righe[arg_alti[migliora_alti]]
        bassi = np.minimum(bassi, nuovi_bassi)
        alti = np.maximum(alti, nuovi_alti)

    # Quando un testimone dà già un lato garantito dalla stima, basta uno per
    # l'altro lato. Se la stima garantisce entrambi, ne basta uno di non vacuità.
    testimoni_alti[alti <= stime] = -1
    testimoni_bassi[(bassi >= stime) & (testimoni_alti >= 0)] = -1
    testimoni = np.union1d(testimoni_bassi, testimoni_alti)
    return Estremi(np.minimum(bassi, stime), np.maximum(alti, stime),
                   bassi != sentinella, testimoni[testimoni >= 0])


def limiti_esclusioni(n, m, masse, effetti, interni):
    c = n - m
    sentinella = n * m * c + 1
    # Una coppia senza testimoni può rendere fallimentare ogni rettangolo che la contiene.
    bassi = np.where(interni.definiti, interni.bassi, sentinella).reshape(m + 1, c + 1)
    alti = np.where(interni.definiti, interni.alti, -sentinella).reshape(m + 1, c + 1)
    bassi = np.maximum.accumulate(bassi[:, ::-1], axis=1)[:, ::-1]
    bassi = np.maximum.accumulate(bassi, axis=0).ravel()
    alti = np.minimum.accumulate(alti[::-1], axis=0)[::-1]
    alti = np.minimum.accumulate(alti, axis=1).ravel()
    limiti = np.empty(len(effetti), dtype=np.int64)
    for inizio in range(0, len(effetti), BLOCCO):
        righe = slice(inizio, inizio + BLOCCO)
        centro = effetti[righe, None]
        possibili_perdite = (bassi > centro) | (alti < centro)
        limiti[righe] = np.where(possibili_perdite, masse[righe], 0).sum(axis=1)
    return limiti


def candidati_mirati(n, m, masse, effetti, interni, limiti, budget, esaminati):
    """Seleziona le tabelle capaci di correggere un confronto sopra budget."""
    forma = m + 1, n - m + 1
    sentinella = n * m * (n - m) + 1
    bersagli_bassi = np.full(masse.shape[1], -sentinella, dtype=np.int64)
    bersagli_alti = np.full(masse.shape[1], sentinella, dtype=np.int64)
    for riga in np.flatnonzero(limiti > budget):
        effetto = effetti[riga]
        supporto = (masse[riga] > 0).reshape(forma)
        raggiunge_basso = np.logical_or.accumulate(supporto[::-1], axis=0)[::-1]
        raggiunge_basso = np.logical_or.accumulate(raggiunge_basso, axis=1).ravel()
        raggiunge_alto = np.logical_or.accumulate(supporto[:, ::-1], axis=1)[:, ::-1]
        raggiunge_alto = np.logical_or.accumulate(raggiunge_alto, axis=0).ravel()
        corregge_bassi = raggiunge_basso & (effetto < interni.bassi)
        corregge_alti = raggiunge_alto & (effetto > interni.alti)
        bersagli_bassi[corregge_bassi] = np.maximum(bersagli_bassi[corregge_bassi], effetto)
        bersagli_alti[corregge_alti] = np.minimum(bersagli_alti[corregge_alti], effetto)

    rimanenti = np.setdiff1d(np.arange(len(effetti)), esaminati, assume_unique=True)
    blocchi = []
    for inizio in range(0, len(rimanenti), BLOCCO):
        righe = rimanenti[inizio:inizio + BLOCCO]
        centri = effetti[righe, None]
        utile = ((centri <= bersagli_bassi) | (centri >= bersagli_alti) | ~interni.definiti)
        blocchi.append(righe[np.any(utile & (masse[righe] > 0), axis=1)])
    return np.concatenate(blocchi) if blocchi else rimanenti


def costruisci(n, m, mostra_pilota=False):
    vettori, masse, stime, effetti = disegno(n, m)
    totale = comb(n, m)
    budget = totale // 20
    soglia = (totale + 19) // 20
    indici = np.flatnonzero(np.any(vettori == 0, axis=1))
    raggi = raggi_massimi(masse, stime, effetti, indici, soglia)
    interni = estremi_interni(masse, stime, effetti, indici, raggi, soglia)
    limiti = limiti_esclusioni(n, m, masse, effetti, interni)
    if mostra_pilota:
        peggiore = np.argmax(limiti)
        print(f'{len(indici)} tabelle testimoni su {len(vettori)}; '
              f'{len(stime) - interni.definiti.sum()} coppie senza testimoni', flush=True)
        print(f'Limite massimo {limiti[peggiore]} su {totale}, budget {budget}, '
              f'tabella {vettori[peggiore].tolist()}', flush=True)
    aggiunte = candidati_mirati(n, m, masse, effetti, interni, limiti, budget, indici)
    if len(aggiunte):
        raggi_nuovi = raggi_massimi(masse, stime, effetti, aggiunte, soglia)
        indici = np.concatenate((indici, aggiunte))
        raggi = np.concatenate((raggi, raggi_nuovi))
        interni = estremi_interni(masse, stime, effetti, indici, raggi, soglia)
        limiti = limiti_esclusioni(n, m, masse, effetti, interni)

    if not interni.definiti.all() or limiti.max() > budget:
        raise ValueError(f'Certificato insufficiente per n={n}, m={m}, limite={limiti.max()}, budget={budget}')
    raggi_per_riga = np.zeros(len(vettori), dtype=np.int64)
    raggi_per_riga[indici] = raggi
    scelti = interni.testimoni
    certificato = np.column_stack((vettori[scelti], raggi_per_riga[scelti])).tolist()
    if mostra_pilota:
        print(f'{len(aggiunte)} tabelle aggiunte; limite {limiti.max()}; '
              f'{len(certificato)} testimoni bastano per il ricontrollo', flush=True)
    return certificato, len(indici)


def disegni_inferiori():
    return [(n, m) for n in range(3, 53) for m in range(1, (n + 1) // 2)]


def genera(percorso):
    if percorso.exists():
        raise FileExistsError(percorso)
    totale_esaminati = 0
    with TemporaryDirectory(dir=percorso.parent) as cartella:
        temporaneo = Path(cartella) / percorso.name
        with temporaneo.open('x') as file:
            for n, m in disegni_inferiori():
                certificato, esaminati = costruisci(n, m)
                file.write(json.dumps([n, m, certificato], separators=(',', ':')) + '\n')
                totale_esaminati += esaminati
                if m == (n - 1) // 2:
                    print(f'n={n}: {totale_esaminati} code esaminate in totale', flush=True)
        link(temporaneo, percorso)


def verifica_disegno(n, m, certificato):
    vettori, masse, stime, effetti = disegno(n, m)
    indice_per_tabella = {tuple(v): i for i, v in enumerate(vettori.tolist())}
    indici, raggi = [], []
    for riga in certificato:
        if (len(riga) != 5 or any(type(k) is not int for k in riga)
                or tuple(riga[:4]) not in indice_per_tabella or not 0 <= riga[4] <= 2 * n * m * (n - m)):
            raise ValueError(f'Testimone non valido per n={n}, m={m}: {riga}')
        indici.append(indice_per_tabella[tuple(riga[:4])])
        raggi.append(riga[4])
    if len(set(indici)) != len(indici):
        raise ValueError(f'Testimone duplicato per n={n}, m={m}')
    totale = comb(n, m)
    interni = estremi_interni(masse, stime, effetti, np.array(indici, dtype=np.int64),
                              np.array(raggi, dtype=np.int64), (totale + 19) // 20)
    limite = int(limiti_esclusioni(n, m, masse, effetti, interni).max())
    if not interni.definiti.all() or limite > totale // 20:
        raise ValueError(f'Certificato insufficiente per n={n}, m={m}, limite={limite}, budget={totale // 20}')
    return limite, len(vettori)


def verifica(percorso):
    testimoni = tutte = 0
    numero_disegni = 0
    with percorso.open() as file:
        for atteso in disegni_inferiori():
            riga = file.readline()
            if not riga:
                raise ValueError(f'Certificato incompleto: manca il disegno {atteso}')
            n, m, certificato = json.loads(riga)
            if type(n) is not int or type(m) is not int or (n, m) != atteso:
                raise ValueError(f'Disegno inatteso: {(n, m)}, atteso {atteso}')
            limite, tabelle_totali = verifica_disegno(n, m, certificato)
            testimoni += len(certificato)
            tutte += tabelle_totali
            numero_disegni += 1
            if (n, m) == (52, 12):
                print(f'n=52, m=12: {len(certificato)} testimoni, limite {limite}', flush=True)
        if file.readline():
            raise ValueError('Disegno in eccesso nel certificato')
    print(f'Verificati {numero_disegni} disegni, {testimoni} code su {tutte}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    comandi = parser.add_subparsers(dest='comando', required=True)
    pilota = comandi.add_parser('pilota')
    pilota.add_argument('n', type=int)
    pilota.add_argument('m', type=int)
    comandi.add_parser('genera').add_argument('percorso', type=Path)
    comandi.add_parser('verifica').add_argument('percorso', type=Path)
    args = parser.parse_args()
    if args.comando == 'pilota':
        if not (3 <= args.n <= 52 and 0 < 2 * args.m < args.n):
            parser.error('serve 3 <= n <= 52 e 0 < 2*m < n')
        certificato, _ = costruisci(args.n, args.m, mostra_pilota=True)
        verifica_disegno(args.n, args.m, certificato)
    elif args.comando == 'genera':
        genera(args.percorso)
    else:
        verifica(args.percorso)

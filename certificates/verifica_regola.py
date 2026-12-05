"""Verifica indipendente con i due motori della SCHEDA per una regola compatta."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import comb
from pathlib import Path
import sys

from verifica_esatta import (
    ALFA,
    TIPI,
    chiavi_uniche,
    distribuzione_dp,
    ipergeometrica,
    leggi_compatto,
)


N_UNITA, M, N_DOPPI_SUCCESSI = 53, 12, 13
C = N_UNITA - M
TOTALE = comb(N_UNITA, M)
EFFETTO = N_DOPPI_SUCCESSI - N_UNITA


@lru_cache(maxsize=2048)
def distribuzioni(v):
    esiti = [tipo for tipo, totale in zip(TIPI, v) for _ in range(totale)]
    iper = dict(ipergeometrica(v, M))
    dp = distribuzione_dp(esiti, M)
    assert iper == dp and sum(iper.values()) == TOTALE
    tau = Fraction(v[1] - v[2], N_UNITA)
    interi = [(abs(N_UNITA * (C * s - M * t) - M * C * (v[1] - v[2])), peso)
              for (s, t), peso in iper.items()]
    razionali = [(abs(Fraction(s, M) - Fraction(t, C) - tau), peso)
                 for (s, t), peso in dp.items()]
    return interi, razionali


def massimo_superiore(s, t, effetto):
    """Numeratore massimo fra tabelle possibili con effetto almeno effetto/n."""
    stima = Fraction(s, M) - Fraction(t, C)
    if stima >= Fraction(effetto, N_UNITA):
        return TOTALE
    possibili = set()
    for i, j, k, l in product(range(s + 1), range(M - s + 1), range(t + 1), range(C - t + 1)):
        v = (i + k, s - i + l, t - k + j, M - s + C - t - j - l)
        if v[1] - v[2] >= effetto:
            possibili.add(v)
    massimo = 0
    for v in possibili:
        interi, razionali = distribuzioni(v)
        raggio = abs(stima - Fraction(v[1] - v[2], N_UNITA))
        raggio_intero = int(raggio * N_UNITA * M * C)
        a = sum(peso for scarto, peso in interi if scarto >= raggio_intero)
        b = sum(peso for scarto, peso in razionali if scarto >= raggio)
        assert a == b
        massimo = max(massimo, a)
    return massimo


def main(path):
    documento = json.loads(path.read_text(), object_pairs_hook=chiavi_uniche)
    esiti_attesi = [(1, 1)] * N_DOPPI_SUCCESSI + [(0, 1)] * (N_UNITA - N_DOPPI_SUCCESSI)
    specifica = {
        'm': M,
        'esiti': [list(coppia) for coppia in esiti_attesi],
        'regola': {'se_tutti_i_trattati_sono_tra': [N_DOPPI_SUCCESSI, N_UNITA - 1], 'mancanti': [0]},
    }
    if 'blocchi' in documento:
        esiti, m, blocchi, regola = leggi_compatto(documento)
        blocchi_attesi = [(0,), tuple(range(1, N_DOPPI_SUCCESSI)),
                          tuple(range(N_DOPPI_SUCCESSI, N_UNITA))]
        coerente = (esiti, m, blocchi, regola) == (
            esiti_attesi, M, blocchi_attesi, {(0, 0, M): frozenset({0})}
        )
    else:
        coerente = documento == specifica
    if not coerente:
        raise ValueError('Il documento deve descrivere la regola e la tabella di questo certificato')
    coperti = 0
    coperti_completi = 0
    for s in range(M + 1):
        # Se s=0 l'unità 0 (di tipo 11) è di controllo e si rende mancante.
        # Essa resta un successo nell'imputazione bassa, diventa 0 in quella alta.
        upper = massimo_superiore(s, C - (s == 0), EFFETTO)
        upper_completo = upper if s else massimo_superiore(s, C, EFFETTO)
        # Complementando tutti i bit, il limite inferiore diventa superiore.
        lower = massimo_superiore(M - s, 0, -EFFETTO)
        peso = comb(N_DOPPI_SUCCESSI, s) * comb(N_UNITA - N_DOPPI_SUCCESSI, M - s)
        coperto = Fraction(min(upper, lower), TOTALE) >= ALFA
        completo = Fraction(min(upper_completo, lower), TOTALE) >= ALFA
        coperti += peso * coperto
        coperti_completi += peso * completo
        print(s, peso, upper, lower, coperto, flush=True)
    assert coperti == 253355571079 and coperti_completi == 258942424559
    assert 20 * coperti < 19 * TOTALE
    print(f'Copertura = {coperti}/{TOTALE} = {Fraction(coperti, TOTALE)}')
    print('Maschere necessarie per questa tabella:', coperti_completi - (19 * TOTALE + 19) // 20 + 1)


if __name__ == '__main__':
    percorso = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('Controesempio.json')
    main(percorso)

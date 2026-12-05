"""Ricontrolla le maschere fisse e la soglia per le miscele alla taglia minima."""

from fractions import Fraction
from math import comb

from verifica_esatta import ALFA, ipergeometrica
from verifica_regola import (
    C,
    EFFETTO,
    M,
    N_DOPPI_SUCCESSI,
    N_UNITA,
    TOTALE,
    distribuzioni,
    massimo_superiore,
)


def passa(numeratore):
    return Fraction(numeratore, TOTALE) >= ALFA


def verifica_due_code():
    testimone = (12, 0, 40, 1)
    effetto = Fraction(testimone[1] - testimone[2], N_UNITA)
    assert effetto == Fraction(EFFETTO, N_UNITA)
    masse = ipergeometrica(testimone, M)
    interi, razionali = distribuzioni(testimone)
    for s, atteso in ((1, 68_418_609_207), (2, 189_707_551_410)):
        t = C - 1
        assert masse[s, t] > 0
        raggio = abs(Fraction(s, M) - Fraction(t, C) - effetto)
        raggio_intero = raggio * N_UNITA * M * C
        a = sum(peso for scarto, peso in interi if scarto >= raggio_intero)
        b = sum(peso for scarto, peso in razionali if scarto >= raggio)
        assert a == b == atteso and passa(a)
        print(f'Coda testimone per {(s, t)}: {a}/{TOTALE}')


def binomiale(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def perdite_maschera_fissa(esito_trattato, copre_sotto, copre_sopra):
    doppi = N_DOPPI_SUCCESSI - esito_trattato
    singoli = N_UNITA - 1 - doppi
    perdite = massa = 0
    for s in range(M + 1):
        for trattata in (False, True):
            peso = binomiale(doppi, s - trattata * esito_trattato) * binomiale(
                singoli, M - s - trattata * (1 - esito_trattato)
            )
            if not peso:
                continue
            massa += peso
            s_basso = s - trattata * esito_trattato
            s_alto = s + trattata * (1 - esito_trattato)
            t_alto = C - (not trattata)
            if not (copre_sotto[s_basso] and copre_sopra[s_alto, t_alto]):
                perdite += peso
    assert massa == TOTALE
    return perdite


def verifica():
    verifica_due_code()
    copre_sotto = [passa(massimo_superiore(M - s, 0, -EFFETTO)) for s in range(M + 1)]
    copre_sopra = {(s, C): passa(massimo_superiore(s, C, EFFETTO)) for s in range(M + 1)}
    copre_sopra[0, C - 1] = passa(massimo_superiore(0, C - 1, EFFETTO))
    copre_sopra[1, C - 1] = copre_sopra[2, C - 1] = True
    for s in range(3, M + 1):
        assert Fraction(s, M) - Fraction(C - 1, C) >= Fraction(EFFETTO, N_UNITA)
        copre_sopra[s, C - 1] = True
    assert copre_sotto == [s <= 5 for s in range(M + 1)]
    assert all(copre_sopra[s, C] for s in range(M + 1))
    assert not copre_sopra[0, C - 1]

    completa = sum(comb(N_DOPPI_SUCCESSI, s) * comb(N_UNITA - N_DOPPI_SUCCESSI, M - s)
                   for s in range(M + 1) if not copre_sotto[s])
    tipo_11 = perdite_maschera_fissa(1, copre_sotto, copre_sopra)
    tipo_01 = perdite_maschera_fissa(0, copre_sotto, copre_sopra)
    assert (completa, tipo_11, tipo_01) == (7_840_711_151, 10_387_567_671, 11_751_508_587)

    avversa = completa + comb(N_UNITA - N_DOPPI_SUCCESSI, M)
    indipendente = max(completa, tipo_11, tipo_01)
    budget = ALFA * TOTALE
    assert indipendente < budget < avversa == 13_427_564_631
    soglia = (avversa - budget) / (avversa - indipendente)
    assert soglia == Fraction(42_109, 798_312)
    assert soglia * indipendente + (1 - soglia) * avversa == budget
    maschere_minime = TOTALE // 20 + 1 - completa
    assert maschere_minime == 5_498_445_635
    print(f'Esclusioni per maschera vuota, {{0}}, {{13}}: {completa}, {tipo_11}, {tipo_01}')
    print(f'Soglia esatta: {soglia} ({float(soglia):.8%})')
    print(f'Maschere minime nel formato della SCHEDA: {maschere_minime}')


if __name__ == '__main__':
    verifica()

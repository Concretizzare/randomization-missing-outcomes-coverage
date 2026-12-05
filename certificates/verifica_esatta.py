"""Verifica di (6.2) con due calcoli indipendenti, in aritmetica esatta."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import groupby, product
import json
from math import comb, prod
from pathlib import Path
import re
import tempfile

TIPI = ((1, 1), (1, 0), (0, 1), (0, 0))
ALFA = Fraction(1, 20)


def tabelle(n):
    for a in range(n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                yield a, b, c, n - a - b - c


def ipergeometrica(v, m):
    """Molteplicità dei conteggi osservati (successi trattati, successi controlli)."""
    osservazioni = Counter()
    for a in range(v[0] + 1):
        for b in range(max(0, m - a - v[2] - v[3]), min(v[1], m - a) + 1):
            for c in range(max(0, m - a - b - v[3]), min(v[2], m - a - b) + 1):
                d = m - a - b - c
                osservazioni[a + b, v[0] + v[2] - a - c] += prod(
                    comb(totale, scelti) for totale, scelti in zip(v, (a, b, c, d))
                )
    return osservazioni


def estremi_interi(n, m, alfa):
    """Alg. 2.3 con (2.14), code ipergeometriche e scala comune n*m*(n-m)."""
    c = n - m
    massa = comb(n, m)
    scala = n * m * c
    code = {}
    for v in tabelle(n):
        tau = (v[1] - v[2]) * m * c
        distribuzione = Counter()
        for (s, t), peso in ipergeometrica(v, m).items():
            distribuzione[abs(n * (c * s - m * t) - tau)] += peso
        coda = 0
        for scarto, peso in sorted(distribuzione.items(), reverse=True):
            coda += peso
            if coda * alfa.denominator >= massa * alfa.numerator:
                code[v] = scarto
                break

    estremi = {}
    for s, t in product(range(m + 1), range(c + 1)):
        stimato = n * (c * s - m * t)
        minimo = massimo = stimato
        definito = False
        for i, j, k, l in product(range(s + 1), range(m - s + 1),
                                  range(t + 1), range(c - t + 1)):
            v = (i + k, s - i + l, t - k + j, m - s + c - t - j - l)
            tau = (v[1] - v[2]) * m * c
            if abs(stimato - tau) <= code[v]:
                definito = True
                minimo, massimo = min(minimo, tau), max(massimo, tau)
        if not definito:
            raise ValueError(f'Alg. 2.3 senza estremi per n={n}, m={m}, osservati={(s, t)}')
        estremi[s, t] = Fraction(minimo, scala), Fraction(massimo, scala)
    return estremi


def distribuzione_dp(esiti, m):
    """Ogni unità genera un ramo controllo e uno trattamento."""
    stati = Counter({(0, 0, 0): 1})
    n = len(esiti)
    for i, (trattamento, controllo) in enumerate(esiti):
        prossimi = Counter()
        for (k, s, t), peso in stati.items():
            if i - k < n - m:
                prossimi[k, s, t + controllo] += peso
            if k < m:
                prossimi[k + 1, s + trattamento, t] += peso
        stati = prossimi
    return {(s, t): peso for (_, s, t), peso in stati.items()}


def estremi_razionali(n, m, alfa, distribuzione=distribuzione_dp):
    """Tabelle possibili solo sul supporto del DP; inversione con Fraction."""
    c = n - m
    stime = {(s, t): Fraction(s, m) - Fraction(t, c)
             for s, t in product(range(m + 1), range(c + 1))}
    estremi = {}
    for v in tabelle(n):
        esiti = [tipo for tipo, totale in zip(TIPI, v) for _ in range(totale)]
        assegnazioni = distribuzione(esiti, m)
        tau = Fraction(sum(a - b for a, b in esiti), n)
        scarti = {o: abs(stime[o] - tau) for o in assegnazioni}
        masse = Counter()
        for o, peso in assegnazioni.items():
            masse[scarti[o]] += peso
        compatibili = set()
        coda = 0
        totale = sum(assegnazioni.values())
        for scarto in sorted(masse, reverse=True):
            coda += masse[scarto]
            if Fraction(coda, totale) >= alfa:
                compatibili.add(scarto)
        for o, scarto in scarti.items():
            if scarto in compatibili:
                basso, alto = estremi.get(o, (stime[o], stime[o]))
                estremi[o] = min(basso, tau), max(alto, tau)
    if estremi.keys() != stime.keys():
        raise ValueError(f'Alg. 2.3 senza estremi per n={n}, m={m}: {stime.keys() - estremi.keys()}')
    return estremi


def conta_interi(esiti, m, maschere, estremi):
    n = len(esiti)
    v = tuple(esiti.count(tipo) for tipo in TIPI)
    tau = Fraction(v[1] - v[2], n)
    coperti = sum(peso for o, peso in ipergeometrica(v, m).items()
                  if estremi[o][0] <= tau <= estremi[o][1])
    for trattati, mancanti in maschere.items():
        s = sum(esiti[i][0] for i in trattati)
        t = sum(esiti[i][1] for i in range(n) if i not in trattati)
        ms = sum(esiti[i][0] for i in mancanti & trattati)
        mt = sum(esiti[i][1] for i in mancanti - trattati)
        basso = estremi[s - ms, t + len(mancanti - trattati) - mt][0]
        alto = estremi[s + len(mancanti & trattati) - ms, t - mt][1]
        coperti += int(basso <= tau <= alto) - int(estremi[s, t][0] <= tau <= estremi[s, t][1])
    return coperti


def conta_razionali(esiti, m, maschere, estremi):
    tau = sum((Fraction(a - b, len(esiti)) for a, b in esiti), Fraction())
    masse = distribuzione_dp(esiti, m)
    coperti = 0
    eccezioni = 0
    for z, j in maschere.items():
        bracci = [[(i, a if i in z else b) for i, (a, b) in enumerate(esiti)
                   if (i in z) == trattato] for trattato in (True, False)]
        masse[tuple(sum(y for _, y in braccio) for braccio in bracci)] -= 1
        ym = tuple(sum(y if i not in j else r for i, y in braccio)
                   for r, braccio in enumerate(bracci))
        yp = tuple(sum(y if i not in j else 1 - r for i, y in braccio)
                   for r, braccio in enumerate(bracci))
        eccezioni += estremi[ym][0] <= tau <= estremi[yp][1]
    coperti = sum(peso for o, peso in masse.items() if estremi[o][0] <= tau <= estremi[o][1])
    return coperti + eccezioni


def estremi_avversi(estremi, m, c):
    """Massimi inferiori e minimi superiori, tramite due scansioni 2D."""
    bassi, alti = {}, {}
    for s, t in product(range(m + 1), range(c, -1, -1)):
        x = estremi[s, t][0]
        bassi[s, t] = max(x, bassi.get((s - 1, t), x), bassi.get((s, t + 1), x))
    for s, t in product(range(m, -1, -1), range(c + 1)):
        x = estremi[s, t][1]
        alti[s, t] = min(x, alti.get((s + 1, t), x), alti.get((s, t - 1), x))
    return {o: (bassi[o], alti[o]) for o in estremi}


def minimi_per_taglia(n):
    peggiori = [Fraction(1), Fraction(1)]
    for m in range(1, n):
        if 2 * m == n:
            continue
        interi = estremi_interi(n, m, ALFA)
        razionali = estremi_razionali(n, m, ALFA)
        if interi != razionali:
            raise ValueError(f'estremi discordanti per n={n}, m={m}')
        avversi = estremi_avversi(interi, m, n - m)
        diretto = {
            (s, t): (
                max(razionali[a, b][0] for a, b in product(range(s + 1), range(t, n - m + 1))),
                min(razionali[a, b][1] for a, b in product(range(s, m + 1), range(t + 1))),
            )
            for s, t in razionali
        }
        for v in tabelle(n):
            tau = Fraction(v[1] - v[2], n)
            pesi_a = ipergeometrica(v, m)
            pesi_b = distribuzione_dp([tipo for tipo, q in zip(TIPI, v) for _ in range(q)], m)
            a = sum(p for o, p in pesi_a.items() if avversi[o][0] <= tau <= avversi[o][1])
            b = sum(p for o, p in pesi_b.items() if diretto[o][0] <= tau <= diretto[o][1])
            if a != b:
                raise ValueError(f'coperture peggiori discordanti per n={n}, m={m}, v={v}')
            peggiori[0] = min(peggiori[0], Fraction(a, comb(n, m)))
            peggiori[1] = min(peggiori[1], Fraction(b, sum(pesi_b.values())))
    return peggiori


def leggi_disegno(data):
    esiti = data['esiti']
    m = data['m']
    n = len(esiti)
    if type(m) is not int or not 0 < m < n or 2 * m == n:
        raise ValueError('serve un disegno sbilanciato con 0 < m < n')
    if not isinstance(esiti, list) or not all(
        isinstance(coppia, list) and len(coppia) == 2 and
        all(type(b) is int and b in (0, 1) for b in coppia) for coppia in esiti
    ):
        raise ValueError('esiti: lista di coppie [y(1), y(0)] binarie')

    return [tuple(coppia) for coppia in esiti], m


def insieme_indici(indici, n):
    if not isinstance(indici, list) or not all(type(i) is int and 0 <= i < n for i in indici):
        raise ValueError('indici interi tra 0 e n-1')
    elementi = frozenset(indici)
    if len(elementi) != len(indici):
        raise ValueError('indice ripetuto')
    return elementi


def leggi_esempio(data):
    esiti, m = leggi_disegno(data)
    n = len(esiti)
    maschere = {}
    for caso in data['maschere']:
        z = insieme_indici(caso['trattati'], n)
        j = insieme_indici(caso['mancanti'], n)
        if len(z) != m or z in maschere:
            raise ValueError('assegnazione ripetuta o di taglia errata')
        maschere[z] = j
    return esiti, m, maschere


def chiavi_uniche(coppie):
    oggetto = {}
    for chiave, valore in coppie:
        if chiave in oggetto:
            raise ValueError(f'chiave JSON ripetuta: {chiave}')
        oggetto[chiave] = valore
    return oggetto


def leggi_riferimento(riferimento):
    if not isinstance(riferimento, dict) or set(riferimento) != {'file', 'sha256'}:
        raise ValueError('certificato_minimalita: servono file e sha256')
    nome, impronta = riferimento['file'], riferimento['sha256']
    if not isinstance(nome, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*\.jsonl', nome):
        raise ValueError('certificato_minimalita: serve il nome di un file JSONL nella cartella')
    if not isinstance(impronta, str) or not re.fullmatch(r'[0-9a-f]{64}', impronta):
        raise ValueError('certificato_minimalita: impronta SHA-256 non valida')
    return nome, impronta


def leggi_compatto(data):
    richiesti = {'esiti', 'm', 'blocchi', 'regola'}
    if not richiesti <= data.keys() <= richiesti | {'certificato_minimalita'}:
        raise ValueError('formato compatto: servono esiti, m, blocchi e regola')
    if 'certificato_minimalita' in data:
        leggi_riferimento(data['certificato_minimalita'])
    esiti, m = leggi_disegno(data)
    if not isinstance(data['blocchi'], list) or not isinstance(data['regola'], list):
        raise ValueError('blocchi e regola devono essere liste')
    blocchi = []
    visti = set()
    for blocco in data['blocchi']:
        indici = insieme_indici(blocco, len(esiti))
        if not indici or visti & indici or len({esiti[i] for i in indici}) != 1:
            raise ValueError('blocchi non vuoti, disgiunti e con esiti potenziali identici')
        visti.update(indici)
        blocchi.append(tuple(blocco))
    if len(visti) != len(esiti):
        raise ValueError('i blocchi devono coprire tutte le unità')

    regola = {}
    for caso in data['regola']:
        if not isinstance(caso, dict) or set(caso) != {'trattati', 'mancanti'}:
            raise ValueError('ogni voce richiede trattati e mancanti')
        trattati = caso['trattati']
        if (not isinstance(trattati, list) or len(trattati) != len(blocchi)
                or not all(type(k) is int and 0 <= k <= len(blocco)
                           for k, blocco in zip(trattati, blocchi))
                or sum(trattati) != m):
            raise ValueError('vettore dei trattati per blocco non valido')
        vettore = tuple(trattati)
        if vettore in regola:
            raise ValueError('classe ripetuta')
        regola[vettore] = insieme_indici(caso['mancanti'], len(blocchi))
    return esiti, m, blocchi, regola


def distribuzione_dp_compatta(esiti, m):
    """Ricorrenza per unità. Ogni cifra intera contiene uno stato (s,t)."""
    n = len(esiti)
    c = n - m
    byte = (comb(n, m).bit_length() + 7) // 8
    stati = [1] + [0] * m
    for i, (trattamento, controllo) in enumerate(esiti, 1):
        passo_s = trattamento * (c + 1) * byte * 8
        passo_t = controllo * byte * 8
        basso, alto = max(0, i - c), min(i, m)
        for k in range(alto, basso - 1, -1):
            trattati = stati[k - 1] << passo_s if k else 0
            controlli = stati[k] << passo_t if i - k <= c else 0
            stati[k] = controlli + trattati
        # Questo stato era valido al passo precedente e ora ha troppi controlli.
        if basso:
            stati[basso - 1] = 0

    # Anche per un prefisso, i pesi di uno stato valido sono al più C(n,m):
    # ogni scelta distinta nel prefisso ha almeno un'estensione distinta.
    cifre = stati[m].to_bytes((m + 1) * (c + 1) * byte, 'little')
    osservazioni = {}
    for i in range(0, len(cifre), byte):
        peso = int.from_bytes(cifre[i:i + byte], 'little')
        if peso:
            osservazioni[divmod(i // byte, c + 1)] = peso
    return osservazioni


def conta_blocchi_interi(esiti, m, blocchi, regola, estremi):
    coperti = conta_interi(esiti, m, {}, estremi)
    tau = Fraction(sum(a - b for a, b in esiti), len(esiti))
    tipi = [esiti[blocco[0]] for blocco in blocchi]
    for vettore, mancanti in regola.items():
        controlli = [len(blocco) - k for blocco, k in zip(blocchi, vettore)]
        s = sum(a * k for (a, _), k in zip(tipi, vettore))
        t = sum(b * k for (_, b), k in zip(tipi, controlli))
        ms = sum(tipi[i][0] * vettore[i] for i in mancanti)
        mt = sum(tipi[i][1] * controlli[i] for i in mancanti)
        basso = estremi[s - ms, t + sum(controlli[i] for i in mancanti) - mt][0]
        alto = estremi[s + sum(vettore[i] for i in mancanti) - ms, t - mt][1]
        peso = prod(comb(len(blocco), k) for blocco, k in zip(blocchi, vettore))
        coperti += peso * (int(basso <= tau <= alto) - int(estremi[s, t][0] <= tau <= estremi[s, t][1]))
    return coperti


def conta_blocchi_razionali(esiti, m, blocchi, regola, estremi):
    tau = sum((Fraction(a - b, len(esiti)) for a, b in esiti), Fraction())
    masse = distribuzione_dp_compatta(esiti, m)
    pesi = []
    for blocco in blocchi:
        riga = [1]
        for _ in blocco:
            riga = [a + b for a, b in zip([0] + riga, riga + [0])]
        pesi.append(riga)

    eccezioni = 0
    for vettore, mancanti in regola.items():
        # Un rappresentante etichettato della classe basta per le imputazioni.
        z = {i for blocco, k in zip(blocchi, vettore) for i in blocco[:k]}
        j = {i for b in mancanti for i in blocchi[b]}
        bracci = [[(i, a if i in z else b) for i, (a, b) in enumerate(esiti)
                   if (i in z) == trattato] for trattato in (True, False)]
        peso = prod(riga[k] for riga, k in zip(pesi, vettore))
        o = tuple(sum(y for _, y in braccio) for braccio in bracci)
        masse[o] -= peso
        ym = tuple(sum(y if i not in j else r for i, y in braccio)
                   for r, braccio in enumerate(bracci))
        yp = tuple(sum(y if i not in j else 1 - r for i, y in braccio)
                   for r, braccio in enumerate(bracci))
        eccezioni += peso * (estremi[ym][0] <= tau <= estremi[yp][1])
    return eccezioni + sum(peso for o, peso in masse.items() if estremi[o][0] <= tau <= estremi[o][1])


def formato_compatto(esempio):
    return isinstance(esempio, dict) and ('blocchi' in esempio or 'regola' in esempio)


def leggi_certificato(riferimento, cartella, n_esempio):
    nome, impronta = leggi_riferimento(riferimento)
    if cartella is None:
        raise ValueError('indicare la cartella del certificato di minimalità')
    directory = Path(cartella).resolve()
    percorso = (directory / nome).resolve()
    if percorso.parent != directory:
        raise ValueError('il certificato deve trovarsi nella cartella indicata')
    contenuto = percorso.read_bytes()
    if sha256(contenuto).hexdigest() != impronta:
        raise ValueError('SHA-256 del certificato di minimalità discordante')

    attesi = [(n, m) for n in range(3, n_esempio) for m in range(1, (n + 1) // 2)]
    righe = contenuto.splitlines()
    if len(righe) != len(attesi):
        raise ValueError('numero di disegni nel certificato errato')
    disegni = []
    for numero, (riga, (n, m)) in enumerate(zip(righe, attesi), 1):
        record = json.loads(riga)
        if (not isinstance(record, list) or len(record) != 3
                or type(record[0]) is not int or type(record[1]) is not int
                or record[:2] != [n, m]
                or not isinstance(record[2], list) or not record[2]):
            raise ValueError(f'certificato, riga {numero}: atteso il disegno {(n, m)} con testimoni')
        visti = set()
        for voce in record[2]:
            if (not isinstance(voce, list) or len(voce) != 5
                    or not all(type(x) is int and x >= 0 for x in voce)
                    or sum(voce[:4]) != n):
                raise ValueError(f'certificato, riga {numero}: testimone malformato')
            v = tuple(voce[:4])
            if v in visti:
                raise ValueError(f'certificato, riga {numero}: tabella testimone ripetuta')
            visti.add(v)
        disegni.append((n, m, record[2]))
    return disegni


def polinomi_per_taglia(n):
    """Coefficienti esatti come cifre in base 2**(n+1), senza riporti."""
    bit = n + 1
    uni = ((1 << (bit * (n + 1))) - 1) // ((1 << bit) - 1)
    binomiali = [[comb(a, k) for k in range(a + 1)] for a in range(n + 1)]

    @lru_cache(maxsize=None)
    def polinomio(a, b, k):
        basso, alto = max(0, k - b), min(a, k)
        pesi = sum((binomiali[a][i] * binomiali[b][k - i]) << (bit * i)
                   for i in range(basso, alto + 1))
        # La moltiplicazione per 1 + X + ... + X**n dà le somme cumulative.
        return basso, alto, pesi, pesi * uni, binomiali[a + b][k]

    return polinomio


def estremi_testimoni(n, m, testimoni, polinomio):
    c, bit = n - m, n + 1
    maschera = (1 << bit) - 1
    scala_effetto = m * c
    soglia = (comb(n, m) + 19) // 20
    stime = {(s, t): n * (c * s - m * t) for s, t in product(range(m + 1), range(c + 1))}
    bassi, alti = stime.copy(), stime.copy()
    definiti = set()
    for a, b, d, e, raggio in testimoni:
        effetto = (b - d) * scala_effetto
        coda = 0
        for s in range(max(0, m - d - e), min(m, a + b) + 1):
            p_min, p_max, p, _, _ = polinomio(a, b, s)
            q_min, q_max, q, _, _ = polinomio(d, e, m - s)
            # L'esponente di P*Q conta i trattati con y(0)=1.
            h_min, h_max = p_min + q_min, p_max + q_max
            masse = (p * q) >> (bit * h_min)
            for h in range(h_min, h_max + 1):
                peso = masse & maschera
                masse >>= bit
                if peso:
                    o = (s, a + d - h)
                    scarto = abs(stime[o] - effetto)
                    if scarto >= raggio:
                        coda += peso
                    if scarto <= raggio:
                        definiti.add(o)
                        bassi[o] = min(bassi[o], effetto)
                        alti[o] = max(alti[o], effetto)
        if coda < soglia:
            raise ValueError(f'coda testimone insufficiente per {(n, m)}, tabella {(a, b, d, e)}')

    if definiti != stime.keys():
        raise ValueError(f'osservati senza testimoni per {(n, m)}')
    # Il complemento dei bit riflette stima, effetto e intervallo.
    # Aggiungendo anche i testimoni riflessi si ottengono limiti simmetrici.
    return {(s, t): (min(bassi[s, t], -alti[m - s, c - t]),
                     max(alti[s, t], -bassi[m - s, c - t]))
            for s, t in stime}


def limite_esclusioni(n, m, estremi, polinomio):
    c, bit = n - m, n + 1
    maschera = (1 << bit) - 1
    budget = comb(n, m) // 20
    avversi = estremi_avversi(estremi, m, c)
    # Entrambi gli estremi avversi decrescono in t. Per s ed effetto fissati
    # le osservazioni non segnalate formano quindi un intervallo in t.
    bassi = [[-avversi[s, t][0] for t in range(c + 1)] for s in range(m + 1)]
    alti = [[-avversi[s, t][1] for t in range(c + 1)] for s in range(m + 1)]
    ammessi = [
        [(bisect_left(bassi[s], -delta * m * c), bisect_right(alti[s], -delta * m * c) - 1)
         for s in range(m + 1)]
        for delta in range(n + 1)
    ]

    massimo = 0
    for a, b, d, e in tabelle(n):
        if (b, a) < (d, e):
            continue  # L'altra tabella della coppia complementare è controllata.
        esclusi = 0
        for s in range(max(0, m - d - e), min(m, a + b) + 1):
            t_min, t_max = ammessi[b - d][s]
            if (t_min, t_max) == (0, c):
                continue
            p_min, p_max, p, _, massa_p = polinomio(a, b, s)
            q_min, q_max, _, cumulata_q, massa_q = polinomio(d, e, m - s)
            # t = a + d - h. Le due code disgiunte fuori dal tratto valido
            # contano una volta sola ciascuna assegnazione.
            lo, hi = a + d - t_max, a + d - t_min
            h_min, h_max = p_min + q_min, p_max + q_max
            if lo > hi or hi < h_min or h_max < lo:
                esclusi += massa_p * massa_q
            elif h_min < lo or hi < h_max:
                cumulata = p * cumulata_q
                if h_min < lo:
                    esclusi += (cumulata >> (bit * (lo - 1))) & maschera
                if hi < h_max:
                    esclusi += massa_p * massa_q - ((cumulata >> (bit * hi)) & maschera)
        if esclusi > budget:
            raise ValueError(f'limite del certificato sopra il budget per {(n, m)}, tabella {(a, b, d, e)}')
        massimo = max(massimo, esclusi)
    return massimo


def certifica_minimalita(riferimento, cartella, n_esempio):
    disegni = leggi_certificato(riferimento, cartella, n_esempio)
    per_taglia = {}
    for n, bracci in groupby(disegni, key=lambda record: record[0]):
        polinomio = polinomi_per_taglia(n)
        minimo = Fraction(1)
        for _, m, testimoni in bracci:
            estremi = estremi_testimoni(n, m, testimoni, polinomio)
            esclusi = limite_esclusioni(n, m, estremi, polinomio)
            totale = comb(n, m)
            minimo = min(minimo, Fraction(totale - esclusi, totale))
        per_taglia[str(n)] = str(minimo)
        polinomio.cache_clear()
    return per_taglia


def calcola(esempio, alfa):
    if formato_compatto(esempio):
        esiti, m, blocchi, regola = leggi_compatto(esempio)
        n = len(esiti)
        interi = estremi_interi(n, m, alfa)
        razionali = estremi_razionali(n, m, alfa, distribuzione_dp_compatta)
        a = conta_blocchi_interi(esiti, m, blocchi, regola, interi)
        b = conta_blocchi_razionali(esiti, m, blocchi, regola, razionali)
        if interi != razionali or a != b:
            raise ValueError('i due calcoli di estremi e copertura non coincidono')
        return n, m, a, b
    esiti, m, maschere = leggi_esempio(esempio)
    n = len(esiti)
    interi = estremi_interi(n, m, alfa)
    razionali = estremi_razionali(n, m, alfa)
    a = conta_interi(esiti, m, maschere, interi)
    b = conta_razionali(esiti, m, maschere, razionali)
    if interi != razionali or a != b:
        raise ValueError('i due calcoli di estremi e copertura non coincidono')
    return n, m, a, b


def verifica(contenuto, minimo=False, *, cartella_certificato=None):
    esempio = json.loads(contenuto)
    compatto = formato_compatto(esempio)
    if compatto:
        esempio = json.loads(contenuto, object_pairs_hook=chiavi_uniche)
    n, m, a, b = calcola(esempio, ALFA)
    totale = comb(n, m)
    confuta = 20 * a < 19 * totale
    piu_piccoli = {}
    prova_minimalita = {}
    minimo_certificato = False
    if confuta and minimo:
        if compatto and (n > 3 or 'certificato_minimalita' in esempio):
            riferimento = esempio.get('certificato_minimalita')
            if riferimento is None:
                raise ValueError('il formato compatto richiede certificato_minimalita per --minimo')
            limiti = certifica_minimalita(riferimento, cartella_certificato, n)
            prova_minimalita = dict(certificato_minimalita=riferimento,
                                    limiti_inferiori_per_taglia=limiti)
            minimo_certificato = True
        else:
            for i in range(3, n):
                inferiori = minimi_per_taglia(i)
                piu_piccoli[str(i)] = [str(x) for x in inferiori]
                if inferiori[0] < 1 - ALFA:
                    break
            minimo_certificato = all(
                Fraction(coppia[0]) >= 1 - ALFA for coppia in piu_piccoli.values()
            )
    return dict(verdict='accepted' if confuta else 'rejected', tipo='confutazione',
                problema='vita-copertura', file='Controesempio.json', sha256=sha256(contenuto).hexdigest(),
                n=n, m=m, alfa=str(ALFA), assegnazioni=totale, coperti=[a, b],
                copertura=str(Fraction(a, totale)), minimo_certificato=minimo_certificato,
                minimi_per_taglia=piu_piccoli, **prova_minimalita)


def test():
    piccolo = {'esiti': [[0, 0]] * 3, 'm': 1, 'maschere': [{'trattati': [0], 'mancanti': [1]}]}
    assert calcola(piccolo, ALFA) == (3, 1, 3, 3)
    assert verifica(json.dumps(piccolo).encode(), True)['verdict'] == 'rejected'
    assert minimi_per_taglia(3) == [Fraction(1), Fraction(1)]
    audit = {'esiti': [[1, 1]] * 11 + [[0, 1]] * 3 + [[0, 0]] * 6, 'm': 3,
             'maschere': [{'trattati': [11, 12, 13], 'mancanti': [0]}]}
    assert calcola(audit, Fraction(109, 500)) == (20, 3, 891, 891)
    assert verifica(json.dumps(audit).encode())['verdict'] == 'rejected'
    print('OK: caso piccolo, scansione a n=3, audit P003-E004 (891/1140) respinto a 1/20')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('esempio', type=Path, nargs='?')
    parser.add_argument('--minimo', action='store_true')
    parser.add_argument('--cartella-certificato', type=Path)
    parser.add_argument('--test', action='store_true')
    args = parser.parse_args()
    if args.test:
        test()
        return
    if args.esempio is None:
        parser.error('indica Controesempio.json oppure --test')
    try:
        cartella = args.cartella_certificato or args.esempio.parent
        esito = verifica(args.esempio.read_bytes(), args.minimo, cartella_certificato=cartella)
        destinazione = args.esempio.parent / 'verdetto-confutazione.json'
        with tempfile.NamedTemporaryFile(mode='w', dir=destinazione.parent, delete=False) as file:
            file_temp = Path(file.name)
            json.dump(esito, file, indent=2)
            file.write('\n')
        file_temp.replace(destinazione)
    except (OSError, ValueError, IndexError, KeyError, TypeError) as errore:
        parser.exit(2, f'{errore}\n')
    print(esito['verdict'], destinazione)


if __name__ == '__main__':
    main()

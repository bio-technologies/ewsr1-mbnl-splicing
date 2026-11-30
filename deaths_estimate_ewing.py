import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Estimate of yearly deaths from Ewing sarcoma and DSRCT in the United States, cited in the paper introduction ("about one hundred
# deaths per year for each of the two tumors"). A death count is not published: it is estimated as cases per year x (1 - survival at
# 5 years), that is, assuming that almost all deaths fall within the first five years. The calculation of 24/11/2026 had been done by hand.
# Sources of the input values (cited in the paper): Jawad 2009 (Ewing, 1.55 cases per million in whites: used for the whole population
# gives a high estimate, because in the other groups the incidence is lower); Esiashvili 2008 (Ewing, 2,93 per million between 1 and 19 years:
# counting only children and adolescents gives a low estimate); American Cancer Society 2026 (Ewing, 65% alive at 5 years); Lettieri 2014 (DSRCT,
# 0.3 per million, range 0.2-0.5); Waqar 2022 (DSRCT, 23.4% alive at 5 years). Population of the United States on 1 April 2020
# (US Census Bureau, 2020 estimates base, column ESTIMATESBASE2020 of the public file
# https://www2.census.gov/programs-surveys/popest/datasets/2020-2023/national/asrh/nc-est2023-agesex-res.csv, read on 29/11/2026):
# 331,464,948 in total, 79,339,039 between 1 and 19 years.
# usage: python deaths_estimate_ewing.py > paper/estimate_deaths_ew.txt
POP, POP_1_19 = 331464948, 79339039
casi = {'Ewing, stima alta (1,55 per milione a tutta la popolazione)': (1.55e-6 * POP, 0.65),
        'Ewing, stima bassa (2,93 per milione, solo 1-19 anni)': (2.93e-6 * POP_1_19, 0.65),
        'DSRCT, centrale (0,3 per milione)': (0.3e-6 * POP, 0.234),
        'DSRCT, bassa (0,2 per milione)': (0.2e-6 * POP, 0.234), 'DSRCT, alta (0,5 per milione)': (0.5e-6 * POP, 0.234)}
for k, (c, s) in casi.items(): print(f'{k}: {c:.0f} casi ogni anno -> {c * (1 - s):.0f} morti ogni anno')
print('nel testo: circa cento morti ogni anno per ciascuno dei due tumori (ordine di grandezza; stime fra 50 e 200)')

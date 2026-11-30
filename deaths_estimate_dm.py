# Estimate of yearly deaths among patients with myotonic dystrophy in the United States (introduction sentence).
# Starting numbers, all from sources cited in the text:
#   prevalence: between 5 and 20 people per 100,000 (Johnson et al., Neurology 2021)
#   mortality: 75 deaths among 367 patients in 10 years (Mathieu et al., Neurology 1999; mean age at death 53.2 years)
#   population of the United States: 331.4 million (2020 census)
# usage: python deaths_estimate_dm.py > paper/estimate_deaths_dm.txt
POP = 331.4e6
mort = 75 / 367 / 10                      # fraction of patients who die each year
print('mortalita annua nella coorte: %.4f (75 morti su 367 pazienti in 10 anni)' % mort)
for f in (5, 20):
    paz = POP * f / 1e5
    print('frequenza %2d ogni 100.000 -> %6.0f pazienti -> %5.0f morti ogni anno' % (f, paz, paz * mort))
print('nel testo: fra 300 e 1.400 morti ogni anno negli Stati Uniti (stima, non un conteggio)')

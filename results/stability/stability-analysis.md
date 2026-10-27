# Laufzeitvergleich der Integrationsverfahren

Untersucht wurde der aktuelle Integrationscode aus `physsim-ws26/physsim/2_stability/main.cpp`. Der Rechenkern von `advance()` wurde automatisch unverändert in ein eigenständiges C++-Programm übernommen; lediglich die Darstellung wurde ausgelassen. Der Projektcode wurde nicht geändert.

## Versuchsaufbau

- Eigen-Vektorrechnung wie im Projekt, g++ mit -O2 und C++17.
- m=1, k=5, L=5, g=-9.8065, Startposition z=-5 und Startgeschwindigkeit 0.
- Alle fünf Verfahren bei h=0.01 und 0.05 sowie gamma=0 und 0.1.
- Pro Lauf 100 Sekunden Simulationszeit; zusätzliche Auswertung nach 20 Sekunden.
- Referenz ist die analytische Lösung am korrekten Zeitpunkt n*h.
- Positionsfehler: größter absoluter Fehler über alle Schritte bis zum jeweiligen Auswertungszeitpunkt.
- Energiekennzahl: E=0.5*m*w²+0.5*k*(z-z_eq)² mit z_eq=-L+m*g/k, normiert auf den Anfangswert. Diese Kennzahl entspricht der mechanischen Energie relativ zur Ruhelage ausschließlich unterhalb des Aufhängungspunktes. Nach einer Überschreitung (first_crossing_s) sind die Energieverhältnisse in der CSV nicht mehr als physikalische Energie zu interpretieren. Positionsfehler bleiben aussagekräftig.

## Ohne Dämpfung: Energie nach 100 Sekunden

| Verfahren | h=0.01: E/E0 | h=0.05: E/E0 |
|---|---:|---:|
| Analytisch | 1.000000 | 1.000000 |
| Expliziter Euler | Modellbereich verlassen | Modellbereich verlassen |
| Symplektischer Euler | 0.990022 | 0.947906 |
| RK2 | 1.000625 | 1.081256 |
| Impliziter Euler | 0.006746 | 1.62e-11 |

Die Energieabweichung des symplektischen Euler am Endzeitpunkt ist Teil einer beschränkten Energieschwankung, keine monotone Dämpfung. RK2 gewinnt bei h=0.05 rund 8.13 % Energie; dies entspricht rund 3.98 % Wachstum des energieäquivalenten Amplitudenmaßes. Impliziter Euler verliert bei h=0.01 rund 99.33 % der Schwingungsenergie.

Expliziter Euler überschreitet den Aufhängungspunkt ohne Dämpfung bei 53.24 s (h=0.01) beziehungsweise 11.10 s (h=0.05). Ab dort unterscheiden sich die vektorielle Federkraft und die negative-z-Annahme der analytischen Referenz. Die Überschreitung ist bereits ein eindeutiges Zeichen der zuvor aufgebauten unphysikalischen Schwingungsamplitude.

## Mit gamma=0.1 und h=0.05

| Verfahren | Energieanteil nach 20 s | Max. Positionsfehler bis 100 s |
|---|---:|---:|
| Exakte Referenz bei t=20 | 13.8402 % | 0 |
| Analytischer Projektcode | 13.8928 % | 0.21154 |
| Expliziter Euler | Modellbereich verlassen | 760.78470 |
| Symplektischer Euler | 13.0645 % | 0.11588 |
| RK2 | 13.8864 % | 0.06728 |
| Impliziter Euler | 0.09855 % | 0.84798 |

Expliziter Euler überschreitet den Aufhängungspunkt hier bei 19.50 s. Mit h=0.01 bleibt er in diesem Versuch dagegen stabil, dämpft jedoch deutlich zu schwach. RK2 liefert bei gamma=0.1 unter den numerischen Verfahren den kleinsten maximalen Positionsfehler: 0.00269 bei h=0.01 und 0.06728 bei h=0.05.

## Zeitversatz der analytischen Implementierung

Im aktuellen Code steht `double t = mTime;`. Nach dem Aufruf wird `mTime` erhöht. Die numerischen Methoden liefern dann bereits den Zustand bei t+h, die analytische Methode noch den Zustand bei t. Deshalb weist auch der analytische Projektcode in der Tabelle einen Positionsfehler auf. Dieser ist ein Zeitversatz und kein Fehler der analytischen Formel. Für einen synchronen Vergleich wäre `t = mTime + mStepSize` passend. Dies wurde im Projekt nicht geändert.

## Rechenzeit ohne Grafik

Pro Parameterkombination und Verfahren wurden sieben Durchläufe mit jeweils einer Million Schritten gemessen. Alle 100 Schritte wurde der Zustand zurückgesetzt, damit instabile Trajektorien den Benchmark nicht mit Überläufen verfälschen. Ein beobachtbarer Ergebnisverbrauch verhindert das vollständige Wegoptimieren. Die Zeit enthält geringen Aufwand für Zurücksetzen und Schleifen, aber keine Fehlerauswertung oder Grafik. Angegeben sind die Spannweiten der vier Medianwerte je Verfahren:

| Verfahren | Gemessene Nanosekunden pro Schritt |
|---|---:|
| Analytisch | 59–82 |
| Expliziter Euler | 27–33 |
| Symplektischer Euler | 55–66 |
| RK2 | 51–86 |
| Impliziter Euler | 27–44 |

Das sind lokale Mikrobenchmarkwerte, keine FPS-Messungen. Die Schwankungen und teilweise ähnliche Werte erlauben keine belastbare allgemeine Rangfolge. Insbesondere sind Compileroptimierung, CPU-Takt und Hintergrundlast relevant. Bei einer Million Schritten entsprechen die Zahlen etwa 27–86 ms. Die Grafikdarstellung des Projekts ist darin nicht enthalten.

## Antwort auf das Goal

Expliziter Euler ist ohne Dämpfung langfristig instabil; mit Dämpfung muss die Schrittweite klein genug sein. Symplektischer Euler bleibt bei den getesteten Schritten ohne Dämpfung beschränkt. RK2 ist trotz Ordnung 2 ohne Dämpfung langfristig instabil; bei den gedämpften Tests ist es stabil und genauer. Impliziter Euler bleibt stabil, erzeugt aber erhebliche numerische Dämpfung. Stabilität garantiert daher weder korrekte Amplitude noch hohe Genauigkeit, und höhere Ordnung garantiert keine bessere Langzeitstabilität.

Die Rohdaten stehen in `stability-results.csv`. Reproduzierbar aus dem Projektordner mit `python3 work/stability-analysis/run.py`; der erzeugte C++-Rechenkern liegt unter `work/stability-analysis/compare.cpp`.

# STR Profile Viewer

Opent `.fsa`- en `.hid`-bestanden van STR-fragmentanalyse, bepaalt de grootte van elke piek met de size standard en benoemt de allelen met een allelische ladder.

Je bestanden blijven op je eigen computer. Het programma werkt zonder installatie en zonder internet.

*English: opens STR fragment files (`.fsa` and `.hid`), sizes the peaks and calls alleles against an allelic ladder. Runs offline in your browser; use the English button at the bottom left.*

<!-- screenshots:start -->
<img src="docs/screenshots/overview.png" alt="STR Profile Viewer met het verzonnen voorbeeld: een profiel met benoemde allelen per kleurstof" width="1200">

<img src="docs/screenshots/compare.png" alt="Een verzonnen mengprofiel naast drie referentieprofielen, met letters bij de verwachte allelen" width="1200">
<!-- screenshots:end -->

## Gebruiken

1. Download `STR-Profile-Viewer.html` bij [Releases](../../releases/latest).
2. Dubbelklik op het bestand. Het opent in je browser (Windows, Mac en Linux).
3. Sleep de bestanden van een run in het venster, met de ladder erbij.

Heb je nog geen eigen bestanden? Open dan het verzonnen voorbeeld op het startscherm.

## Wat het kan

- Een hele plaat tegelijk openen, met een overzicht per well
- De size standard, de kit en de ladder zelf herkennen, en per sample de best passende ladder kiezen
- Alle kleuren onder elkaar tonen, en inzoomen door op een locus te klikken
- Stutter, pull-up, spikes en -A-pieken apart zetten, met de reden erbij
- Pieken zelf aan- of uitzetten, met ongedaan maken
- Loci aanwijzen die je moet nakijken, zoals een mogelijk ontbrekend allel, ongelijke piekhoogtes of meer dan twee allelen
- Alle samples naast elkaar zetten in één tabel
- Een spoor per locus vergelijken met referentieprofielen, en zien welke allelen ontbreken en waarom
- De drempels en filters aanpassen
- De allelen opslaan als CSV en het beeld als PNG

De 31 kits zijn onder andere GlobalFiler, Identifiler, NGM, Yfiler (Plus), PowerPlex 16, 21, Fusion, Fusion 6C, ESI, ESX en Y23, Investigator 24plex en Argus X-12. Bij een andere kit zie je wel de pieken en groottes, maar geen allelen.

## Vergelijken met referenties

Open een sample en kies het tabblad *Vergelijken*. Een referentie is een ander open sample, of een profiel dat je typt, plakt of uit een CSV- of tekstbestand haalt. Deze vormen worden gelezen:

- regels zoals `D3S1358 15 17`
- een tabel van GeneMapper of de CSV van dit programma, met een regel per sample en locus
- een tabel met een kolom per persoon, zoals de export van [STR Practice Cases](https://github.com/svgbml/str-practice-cases)
- een tabel met een regel per persoon en een kolom per locus

Per locus zie je welke allelen van elke referentie in het spoor staan. Bij een ontbrekend allel staat of er geen piek is, of de piek onder de drempel ligt, of welk filter de piek heeft uitgezet. Eén kolom toont allelen die in geen van de gekozen referenties voorkomen. Staan er lage pieken bij een onvolledig locus, dan meldt het programma dat drop-out mogelijk is.

De vergelijking geeft geen bewijswaarde. In een mengprofiel met veel allelen kan een willekeurige persoon ook goed lijken te passen. Beoordeel het spoor daarom eerst zonder referentie, en gebruik voor de bewijswaarde een statistische berekening. Beide staan in de SWGDAM-richtlijn (3.1.1 en 3.2.1).

## Internet en updates

Het gedownloade programma kijkt hoogstens één keer per dag bij GitHub of er een nieuwe versie is. Er gaat niets over je samples mee. Uitzetten kan bij *Uitleg*.

Met *Bijwerken* vervangt het programma zichzelf in Chrome en Edge. In andere browsers download je zo het nieuwe bestand.

Zodra je een eigen bestand opent of een referentie invoert, blokkeert de browser elke verbinding, tot je op *Lijst leegmaken* klikt.

## Waar je op moet letten

- Het programma is bedoeld voor studie en controle. Het is niet gevalideerd voor zaakwerk.
- Het berekent geen aantal donoren, geen likelihood ratio, en het trekt geen conclusie over een match.
- De standaarddrempels zijn algemene waarden. Een lab gebruikt de waarden uit de eigen validatie.
- In een mengprofiel kan een klein allel van de tweede persoon op een stutterplaats liggen. Het filter zet het dan uit.
- Een `*` achter een allel betekent dat het niet in de ladder zit. De naam is dan uit de grootte berekend.
- Een `.hid`-bestand bevat naast de versleutelde gegevens een leesbare kopie. Het programma leest die kopie en ontsleutelt niets. Het kan dus ook niet zien of iemand het bestand heeft aangepast.
- De ladders van Identifiler en Identifiler Plus zijn gelijk. Kies de juiste kit zelf bij *Instellingen*.
- De CSV bevat bestandsnamen en samplenamen, de afbeelding niet.
- In de Nederlandse CSV staan allelen zoals 9.3 als tekst, omdat Excel er anders een datum van maakt. Gebruik de Engelse CSV voor andere programma's.

## Getest

- Alle ladders van de ondersteunde kits in de testbestanden werden herkend.
- 11 samples van één persoon uit de NIST Forensic DNA Open Dataset, elk met vier kits: 900 van de 914 loci kwamen exact overeen met de gepubliceerde genotypes. Bij 12 loci stond er een artefact te veel. Bij 2 loci lag een echt allel net buiten de ladder.
- Dezelfde samples naast de gepubliceerde genotypes van alle 11 personen: bij de eigen persoon waren op 912 van de 914 loci alle allelen aanwezig. Bij een andere persoon was dat op hoogstens 55% van de loci.
- Mengprofielen van 3 tot 5 personen uit dezelfde dataset (PowerPlex Fusion 6C): bij niet-donoren waren op 0 tot 81% van de loci alle allelen aanwezig, bij donoren op 4 tot 100%. Die groepen overlappen, dus dit aandeel wijst geen donor aan.
- De stutterfilters zijn op dezelfde samples ingesteld. Met andere apparatuur kan het resultaat dus slechter zijn.

De testbestanden staan niet in deze repository.

## Hoe het werkt

1. De basislijn wordt van het signaal afgetrokken en de pieken worden gezocht.
2. Dynamisch programmeren zoekt de fragmenten van de size standard.
3. De Local Southern-methode rekent scannummers om naar basenparen.
4. De ladder wordt per kleur op de pieken gelegd en levert de plaats van elk allel in deze run.
5. Een piek krijgt de naam van een ladderallel dat hoogstens 0,5 bp verderop ligt.

## Bronnen

- Local Southern: Elder JK, Southern EM. Measurement of DNA length by gel electrophoresis II. *Anal Biochem* 1983;128:227-231. https://doi.org/10.1016/0003-2697(83)90369-X
- Kits, loci en ladderallelen: OSIRIS, NCBI (publiek domein). https://github.com/ncbi/osiris
- Testbestanden: NIST Forensic DNA Open Dataset. https://doi.org/10.18434/M32157
- Leesbare kopie in `.hid`-bestanden: [DNAforge disclosure letter](https://www.newhaven.edu/_resources/documents/research/forensic-science/dnaforge-disclosure-letter.pdf), University of New Haven
- Drempels, stutter, mengprofielen en vergelijken met referenties: [SWGDAM Interpretation Guidelines for Autosomal STR Typing](https://www.swgdam.org/publications)

## Voor ontwikkelaars

Er zijn geen dependencies. `str.js` bevat het rekenwerk, `compare.js` het vergelijken met referenties, `kits.js` de kits, `app.js` de interface, `text.js` de teksten, `update.js` de updater (uit [tool-starter](https://github.com/svgbml/tool-starter)) en `example.js` het verzonnen voorbeeld.

```
node --test       # tests, met zelfgemaakte bestanden
node build.js     # maakt dist/STR-Profile-Viewer.html
python3 tools/kits.py <map LadderSpecifications van OSIRIS>   # maakt kits.js opnieuw
```

Een nieuwe versie uitbrengen: verhoog `version` in `tool.js` en start bij *Actions* de workflow *Release*. Die maakt de release en zet het programma op de branch `program`, waar de updater kijkt. De updater werkt alleen als de repository openbaar is.

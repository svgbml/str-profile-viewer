"""Makes kits.js from the kit files of OSIRIS (NCBI, public domain).

    git clone https://github.com/ncbi/osiris
    python3 tools/kits.py osiris/osiris/OsirisXML/LadderSpecifications

A kit is {name, dyes, size, standards, loci}; a locus is [name, channel, from, to, [allele, bp], ...].
Channels are numbered as in the instrument file: 1 to 4 is DATA1-4, 5 and up is DATA105 and up.
"""
import json
import pathlib
import sys
import xml.etree.ElementTree as ET

KITS = """Identifiler IdentifilerPlus GlobalFiler NGM NGMSElect SGMPlus SEfilerPlus Minifiler ProfilerPlus Cofiler Yfiler YfilerPlus
PowerPlex16 PowerPlex18D PowerPlex21 PPFusion PPFusion6C PowerPlex_ESI16 PowerPlex_ESI17 PowerPlex_ESX16 PowerPlex_ESX17 PowerPlexS5
PowerPlex1.2 PowerPlexY PPlexY23 GenePrint10 PPGenePrint24 Q_Investigator24plex Q_InvestigatorArgusX12 Q_InvestigatorArgusX12_QS COrDISPlus""".split()

folder = pathlib.Path(sys.argv[1])
# One full list of fragments per size standard. The program finds out itself which ones are missing in a run.
standards, family = {}, {}
for f in ET.parse(folder / 'ILSAndLadderInfo.xml').iter('ILS'):
    lists = [[float(x) for x in s.findtext('Characteristics').split()] for s in f.iter('LaneStandard')]
    name = f.findtext('ILSName')
    standards[name] = max(lists, key=len)
    family[name] = name
    for s in [*f.iter('LaneStandard')]:
        family[s.findtext('Name')] = name
    for s in f.iter('SubFamily'):
        family[s.findtext('SubFamilyName')] = name

num = lambda x: int(float(x)) if float(x) == int(float(x)) else float(x)
kits, used = [], {}
for name in KITS:
    for kit in ET.parse(folder / f'{name}_LadderInfo.xml').iter('Set'):
        channel, dyes = {}, {}
        for c in kit.find('FsaChannelMap'):
            k, f = int(c.findtext('KitChannelNumber')), int(c.findtext('fsaChannelNumber'))
            channel[k], dyes[f] = f, [c.findtext('DyeName'), c.findtext('Color').lower()]
        ls = kit.find('LS') if kit.find('LS') is not None else kit.find('ILS')
        names = [family[n.text] for n in [*ls.iter('LSName'), *ls.iter('ILSName')] if n.text in family]
        size = channel[int(ls.findtext('ChannelNo'))]
        full = []
        for n in names:
            if not any(standards[n] == standards[m] for m in full):
                full.append(n)
        for n in full:
            used[n] = [num(x) for x in standards[n]]
        loci = []
        for l in kit.iter('Locus'):
            sex = {'1': 'X', '2': 'Y'} if l.findtext('Name').upper().startswith('AMEL') else {}
            alleles = [[sex.get(a.findtext('Name'), a.findtext('Name')), float(a.findtext('BP'))] for a in l.iter('Allele')]
            # The distances between the listed alleles are right, but some loci as a whole are not where they run.
            # The search window of OSIRIS is, and it starts about 3 bp before the first allele.
            window = l.findtext('MinGridLSBasePair') or l.findtext('.//MinGrid')
            end = l.findtext('MaxGridLSBasePair') or l.findtext('.//MaxGrid')
            outside = window and (alleles[0][1] < float(window) or alleles[-1][1] > float(end))
            shift = round(float(window) + 3 - alleles[0][1]) if outside else 0
            loci.append([l.findtext('Name'), channel[int(l.findtext('Channel'))], num(float(l.findtext('MinBP')) + shift), num(float(l.findtext('MaxBP')) + shift),
                         [[n, num(bp + shift)] for n, bp in alleles]])
        print(kit.findtext('Name'), 'size', size, full, len(loci), 'loci')
        kits.append({'name': kit.findtext('Name'), 'dyes': [dyes[i] for i in sorted(dyes)], 'channels': sorted(dyes), 'size': size, 'standards': full, 'loci': loci})
text = ('/* Made by tools/kits.py from the kit files of OSIRIS (https://github.com/ncbi/osiris), public domain. Do not edit. */\n'
        'globalThis.STANDARDS = ' + json.dumps(used, separators=(',', ':')) + ';\nglobalThis.KITS = [\n'
        + ',\n'.join(json.dumps(k, separators=(',', ':')) for k in kits) + '\n];\n')
pathlib.Path('kits.js').write_text(text)

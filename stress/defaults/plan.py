"""Print the study prerequisite graph. Read-only, no tracker credentials."""
from graphlib import TopologicalSorter
from pathlib import Path
import csv
import sys

# Numeric IDs refer to existing cards. Text keys map to milestones in IDS.
# The list specifies prerequisites for starting work, not parent membership.
PRE = {
    'design': '1318',
    'rounding': '',
    'panel': 'design',
    '1319': '', '1320': '1319', '1321': '1319',
    '1322': '1318 1320', '1323': '1322 1321',
    '648': 'panel', '650': 'panel 1539', '649': 'panel', '651': 'panel rounding',
    '653': 'panel', '655': 'panel', '656': 'panel', '660': 'panel',
    '1335': '650 648 655', '1336': '649 648 656',
    'profiles': 'panel', 'adaptive': 'profiles 1335 1336',
    'policy': 'adaptive 651 653 660',
    '1337': 'policy 1323',
    '136': '1337', '1063': '136',
    '1324': '1323', '1325': '1323',
    'freeze': '136 1324 1325',
    '1326': 'freeze', '1327': '1326', '1328': '1326',
    '1329': 'freeze', '1330': 'freeze',
    '1331': '1327 1328', '1332': '1326 1328', '1333': '1327 1328',
    '1334': '1331 1332 1329 1330 1333',
    '1338': '', '1339': '1338 136',
    '1340': '1339', '1341': '1339', '1342': '1339',
    '1343': '1340 1341 1342 1337',
    '1299': '1343 1334', 'paper': '1299 1540 1541', '1539': '', '1540': '', '1541': '',
    '602': '74', '606': '602', '605': '604 179',
    '161': '606 605', '181': '691 694 695', '182': '121',
    '179': '181 182', 'promotion': '179 181 182 121 694',
    '91': '',
}
# Closed design contract, open external inputs, standalone summary card.
EXTERNAL = {'1318', '74', '604', '691', '694', '695', '121'}
RELATED = [('650','649'),('648','651'),('653','660'),('655','656'),
           ('655','1329'),('655','1330'),('656','1327'),('656','1328'),
           ('660','1331'),('91','1322'),('91','1335'),('91','1336'),('606','1326'),
           ('1319','panel'), ('649','1090'), ('650','1091'), ('650','1101'), ('rounding','design')]
IDS = {'rounding':'1508', 'design':'1509', 'panel':'1510', 'profiles':'1511',
       'adaptive':'1512', 'policy':'1513', 'freeze':'1514', 'paper':'1515',
       'promotion':'741'}


def layers():
    nodes = {k: v.split() for k, v in PRE.items()}
    unknown = {p for deps in nodes.values() for p in deps} - nodes.keys() - EXTERNAL
    if unknown:
        raise ValueError(unknown)
    sorter = TopologicalSorter(nodes)
    sorter.prepare()
    level = 0
    while sorter.is_active():
        batch = sorter.get_ready()
        for item in sorted(batch):
            yield level, item
        sorter.done(*batch)
        level += 1


if __name__ == "__main__":
    with Path(sys.argv[1]).open('x', newline='', encoding='utf-8-sig') as f:
        writer = csv.writer(f)
        writer.writerow(['structural_layer', 'id', 'key', 'requires', 'related', 'scope'])
        for level, task in layers():
            related = [b if task == a else a for a,b in RELATED if task in (a,b)]
            scope = 'prerequisite' if task in EXTERNAL else ('card' if task.isnumeric() else 'milestone')
            req = [IDS.get(k, k) for k in PRE.get(task, '').split()]
            links = [IDS.get(k, k) for k in related]
            writer.writerow([level, IDS.get(task, task), task, ' '.join(req), ' '.join(links), scope])

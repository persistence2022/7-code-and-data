from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
import csv

def bands(source):
    with Path(source).open(encoding='utf-8-sig', newline='') as fh:
        data=list(csv.DictReader(fh))
    assert len(data)==21
    result=[]
    for label in dict.fromkeys(row['Scale'] for row in data):
        by_class={group:[r for r in data if r['Scale']==label and r['Class']==group]
                  for group in ('Adjacent','Opposite','Uniform')}
        assert [len(x) for x in by_class.values()]==[4,2,1]
        uniform=by_class['Uniform'][0]
        row=dict(Scale=label, Low=uniform['LowRatio'], High=uniform['HighRatio'])
        for p,first,second in [('AdjacentOnly','Adjacent','Opposite'),('AllMixed','Opposite','Uniform')]:
            exceed=max(Decimal(v['LoadUpper']) for v in by_class[first])
            passed=min(Decimal(v['LoadLower']) for v in by_class[second])
            assert exceed < passed
            a=(100*(exceed-1)).quantize(Decimal('0.0001'),rounding=ROUND_CEILING)
            b=(100*(passed-1)).quantize(Decimal('0.0001'),rounding=ROUND_FLOOR)
            if a==100*(exceed-1):
                a+=Decimal('0.0001')
            if b==100*(passed-1):
                b-=Decimal('0.0001')
            assert exceed < 1+a/100 < 1+b/100 < passed
            row[p+'MinPercent']=str(a)
            row[p+'MaxPercent']=str(b)
        assert Decimal(row['AdjacentOnlyMaxPercent'])<Decimal(row['AllMixedMinPercent'])
        for values in by_class.values():
            for v in values:
                assert Decimal(v['UpperAtLowerLoad']) < Decimal('0.8') < Decimal(v['AttainedAtUpperLoad'])
        result.append(row)
    return result

def export(source,destination):
    result=bands(source)
    with Path(destination).open('x',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(result[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(result)
    return result

if __name__=='__main__':
    import sys
    if len(sys.argv)!=2:
        raise SystemExit('Supply one new output CSV path.')
    export(Path(__file__).parent/'results'/'critical_load_intervals.csv',sys.argv[1])

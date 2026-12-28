import taup

def calcSKSSlow(gcarc,depth=0):
    with taup.TauPServer() as taupserver:
        return calcSKSFast(taupserver, gcarc,depth)
def calcSKSFast(taupserver, gcarc,depth=0):
    params = taup.TimeQuery()
    params.phase(["SKKKS", "SKKKKS"])
    params.model('prem')
    params.degree(gcarc)
    params.evdepth(depth)
    timeResult = params.calc(taupserver)
    if len(timeResult.arrivals) == 0:
        print(f"No arrivals...")
    return timeResult
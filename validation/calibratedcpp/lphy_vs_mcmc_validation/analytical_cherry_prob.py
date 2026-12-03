import math

def CDF(birth_rate, death_rate, rho, time):
    num = rho * birth_rate * (1 - math.exp(-time * (birth_rate - death_rate)))
    denom = rho * birth_rate + (birth_rate * (1 - rho) - death_rate) * math.exp(-time * (birth_rate - death_rate))
    Q = num / denom
    return Q

def probOlder(birth_rate, death_rate, rho, time, cherryTime):
    """Probability that a node age is older than cherryTime, given that it is younger than time."""
    CDFt = CDF(birth_rate=birth_rate, death_rate=death_rate, rho=rho, time=time)
    CDFx = CDF(birth_rate=birth_rate, death_rate=death_rate, rho=rho, time=cherryTime)
    return 1 - CDFx / CDFt

def cherryProb(birth_rate, death_rate, rho, time, cherryTime):
    """P(two cherries) for four leaves with stem age `time` and one cherry of age cherryTime."""
    p = probOlder(birth_rate, death_rate, rho, time, cherryTime)
    return (2 - p) / (2 + p)

def cherryProb_root(birth_rate, death_rate, rho, time, cherryTime):
    """As cherryProb, but with root age `time`."""
    p = probOlder(birth_rate, death_rate, rho, time, cherryTime)
    return 1 / (1 + 2 * p)

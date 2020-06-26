# scorings, used for comparing peak properties (height, lw, volume)
# These functions are accessed from dataframes or np.arrays. No zeroDivision error trapping here.

def simpleRatio(v1, v2):
    """
    |𝑉1|/|𝑉2|
    """
    return abs(v1)/abs(v2)

def simplePercentageChange(v1, v2):
    """
    |𝑉2-V1|/|V1|
    """
    c = abs(v2-v1)/abs(v1)
    return c

def percentageChange(v1, v2):
    """
    |𝑉1−𝑉2|/[(𝑉1+𝑉2)/2]
    """
    n = abs(v1-v2)
    d = (v1+v2)/2
    return n/d

def efficiencies(off, on):
    """
    E.G. STD efficiencies. FYI STD <=> off-on
    |off−on|/|off|
    """
    e = (abs(off - on)) / abs(off)
    return e
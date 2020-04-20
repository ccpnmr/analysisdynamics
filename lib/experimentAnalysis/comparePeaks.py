

def percentageChange(v1, v2):
    """
    |𝑉1−𝑉2|[(𝑉1+𝑉2)2
    """
    n = abs(v1-v2)
    d = (v1+v2)/2
    return n/d

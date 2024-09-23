"""

"""
import numpy as np

def thetaToIsotropicOrderParameter(theta):
    """
    Convert the isotropic cone angle to the order parameter S using Woessner's diffusion in a cone model.
    Model:  S = 0.5 * (1 + cos(theta)) * cos(theta)
    Lipari and Szabo. eq A3. from  4558 J. Am. Chem. Soc., Vol, 104, No. 17. 1982
    :param theta: float. The isotropic cone angle (in radians).
    :return: float. The calculated order parameter S.
    """
    return 0.5 * (1 + np.cos(theta)) * np.cos(theta)


def isotropicOrderParameterToTheta(S):
    """
    Convert the isotropic cone order parameter S to the cone angle (theta).
    Model:  theta = acos((sqrt(8*S + 1) - 1) / 2)
    Valid only for -0.125 <= S <= 1.0.
    Lipari and Szabo. from eq A3. from  4558 J. Am. Chem. Soc., Vol, 104, No. 17. 1982

    :param S: float. Order parameter value.
    :return: float. Cone angle theta in radians.
    """
    if not -0.125 <= S <= 1.0:
        return 0.0 if S > 1.0 else 2 * np.pi

    return np.arccos(0.5 * (np.sqrt(8.0 * S + 1) - 1))
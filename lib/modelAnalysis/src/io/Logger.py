"""
logger module

- User logger:
    Focus on user-facing results, such as model performance, final reports, and any other relevant information that would be included in a user report or output.
    Examples:
       info('Model A results saved to model_A_results.csv.')
       warning('Data for Model A contains some anomalies. Results may be affected.')
       error('Failed to generate results report for Model A. Error: %s', str(exception))

- Internal Logger
    Focus on internal, technical details of model operations and system status.
    Examples:
        info('Using parameters for Model A: alpha=0.01, iterations=1000.')
        warning('Model A might be overfitting; validation accuracy dropped from 85% to 80%.')
        error('Exception occurred during Model A fitting: %s', str(exception))

"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2024-05-15 19:54:04 +0100 (Wed, May 15, 2024) $"
__version__ = "$Revision: 3.2.2 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2024-04-04 12:39:28 +0100 (Thu, April 04, 2024) $"

#=========================================================================================
# Start of code
#=========================================================================================

import logging


MF_INTERNAL_LOGGER = '_MF_INTERNAL_Logger'
MF_USR_LOGGER = '_MF_USR_Logger'
LOG_NAME_USR = 'log.txt'
LOG_NAME_INTERNAL = 'internal_log.txt'

class MFLogger:
    _instances = {}

    def __new__(cls, name=MF_USR_LOGGER, logFile=None):
        if name not in cls._instances:
            cls._instances[name] = super().__new__(cls)
            cls._instances[name]._logger = cls._setupLogger(name, logFile)
        elif logFile is not None and not cls._isLogFileSame(cls._instances[name], logFile):
            cls._instances[name]._logger.warning(f"Ignoring logFile parameter for logger '{name}' since it is already initialized with a different log file path.")
        return cls._instances[name]

    @staticmethod
    def _setupLogger(name, logFile=None):
        logger = logging.getLogger(name)
        logger.setLevel(logging.DEBUG)
        formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')

        if logFile:
            fileHandler = logging.FileHandler(logFile)
            fileHandler.setLevel(logging.DEBUG)
            fileHandler.setFormatter(formatter)
            logger.addHandler(fileHandler)

        if not logger.handlers:  # Avoid adding multiple console handlers
            consoleHandler = logging.StreamHandler()
            consoleHandler.setLevel(logging.INFO)
            consoleHandler.setFormatter(formatter)
            logger.addHandler(consoleHandler)

        return logger

    @staticmethod
    def _isLogFileSame(instance, logFile):
        handlers = instance._logger.handlers
        for handler in handlers:
            if isinstance(handler, logging.FileHandler) and handler.baseFilename == logFile:
                return True
        return False

    @property
    def logger(self):
        return self._logger

def getModelAnalysisLogger(name=MF_USR_LOGGER, logFile=None):
    return MFLogger(name=name, logFile=logFile).logger



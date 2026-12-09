import getpass
import json
import logging
import os
from pathlib import Path

from mongoengine import DynamicDocument, connect
from mongoengine.connection import disconnect

from hera.datalayer.document.metadataDocument import MetadataFrame, nonDBMetadataFrame
from hera.utils.logging import get_logger

dbObjects = {}

__all__ = ["nonDBMetadataFrame"]

def getMongoJSON():
    """
    Return the definition of the connection.

    Returns
    -------
        dict
    """
    configFile = Path.home() / '.pyhera' / 'config.json' #X-platform support
    if os.path.isfile(configFile):
        with open(configFile, 'r') as jsonFile:
            mongoConfig = json.load(jsonFile)
    else:
        configData = {getpass.getuser(): dict(username='{username}',
                                              password='{password}',
                                              dbIP='{databaseIP}',
                                              dbName='{databaseName}'
                                              )
                      }

        if not os.path.isdir(os.path.dirname(configFile)):
            os.makedirs(os.path.dirname(configFile))

        with open(configFile, 'w') as jsonFile:
            json.dump(configData, jsonFile, indent=4, sort_keys=True)

        errorMessage = "The config file doesn't exist in the default directory.\n" \
                       "A default config data file named '{}' was created. Please fill it and try again.".format(
            configFile)

        raise IOError(errorMessage)
    return mongoConfig

def addOrUpdateDatabase(connectionName, username, password, databaseIP, databaseName):
    """
        Adding or updating the configuration file.

    Parameters
    ----------
    connectionName : str
            The name of the connection
    username : str
            The user name in the database
    password : str
            The password for the database
    databaseIP : str
            The IP of the database server.
    databaseName : str
            The name of the database

    Returns
    -------

    """
    logger = logging.getLogger("hera.datalayer.addOrUpdateDatabase")
    logger.info(f"Creating the connection {connectionName}")
    configFile = os.path.join(os.environ.get('HOME'), '.pyhera', 'config.json')
    if os.path.isfile(configFile):
        with open(configFile, 'r') as jsonFile:
            mongoConfig = json.load(jsonFile)
    else:
        raise FileNotFoundError(f"{configFile} does not exis. Create it first by importing hera and filling up connection names")

    mongoConfig[connectionName] =  dict(username=username, password=password, dbIP=databaseIP, dbName=databaseName)
    safe_config = {k: v for k, v in mongoConfig[connectionName].items() if k != "password"}
    logger.debug(f"Creating the connection with the data: {safe_config}")

    with open(configFile, 'w') as jsonFile:
        json.dump(mongoConfig, jsonFile, indent=4, sort_keys=True)

    logger.debug(f"Updating the config file {configFile}")

def removeConnection(connectionName):
    """
        Removing the connection name from the configuration file.

    Parameters
    ----------
    connectionName

    Returns
    -------

    """
    logger = logging.getLogger("hera.datalayer.addOrUpdateDatabase")
    logger.info(f"Removing the connection {connectionName}")
    configFile = os.path.join(os.environ.get('HOME'), '.pyhera', 'config.json')
    if os.path.isfile(configFile):
        with open(configFile, 'r') as jsonFile:
            mongoConfig = json.load(jsonFile)
    else:
        raise FileNotFoundError(f"{configFile} does not exis. Create it first by importing hera and filling up connection names")

    # The password stays out of the log and the terminal.
    deletedConnection = {key: value for key, value in mongoConfig[connectionName].items() if key != "password"}
    del mongoConfig[connectionName]
    logger.info(f"Removing the connection {connectionName}: {deletedConnection}")

    with open(configFile, 'w') as jsonFile:
        json.dump(mongoConfig, jsonFile, indent=4, sort_keys=True)

    print(f"Removing the connection {connectionName}")
    print(json.dumps(deletedConnection,indent=4))
    logger.debug(f"Saved the config file {configFile}")


def getDBNamesFromJSON():
    """
    Return the list of connection names defined in the config file.

    Returns
    -------
    list of str
        The connection names from ``~/.pyhera/config.json``.
    """
    mongoConfigJSON = getMongoJSON()
    return [x for x in mongoConfigJSON.keys()]

def getMongoConfigFromJson(connectionName=None):
    """
    Get the MongoDB connection config for a given connection name.

    Parameters
    ----------
    connectionName : str, optional
        The connection name. If None, uses the current OS username.

    Returns
    -------
    dict
        Dictionary with keys: ``username``, ``password``, ``dbIP``, ``dbName``.
    """
    mongoConfigJSON = getMongoJSON()
    mongoConfig = mongoConfigJSON[getpass.getuser()] if connectionName is None else mongoConfigJSON[connectionName]
    
    return mongoConfig
    ## build the connection to the db.


def connectToDatabase(mongoConfig,alias=None):
    """
    Creates a connection to the database according to the mongoConfig.

    Parameters
    ----------

    mongoConfig: dict
                defines the connection to the DB:

                - dbName : the name of the database.
                - dbIP   : the IP of the database
                - username: the unsername to log in with.
                - password : the user password.

                str
                defines a connection string.

                username:password@dbIP/dbName

    alias: str
            An alternative alias. Used mainly for parallel applications.

    Returns
    -------
        mongodb connection.
    """
    logger = get_logger(None, "hera.datalayer.document.connectToDatabase")
    logger.debug("Connecting to DB")
    if isinstance(mongoConfig,str):
        mongoConfig = parseConnectionString(mongoConfig)

    alias = '%s-alias' % mongoConfig['dbName'] if alias is None else alias

    disconnect(alias)
    logger.debug("Closed all prior connections to DB")

    con = connect(alias=alias,
            host=mongoConfig['dbIP'],
            db=mongoConfig['dbName'],
            username=mongoConfig['username'],
            password=mongoConfig['password'],
            authentication_source='admin',
            uuidRepresentation='standard',
            )
    logger.info("Successfuly connected to DB")
    return con


def createDBConnection(connectionName, mongoConfig, alias=None):
    """
    Creates a connection to the database.
    Creates mongoengine objects and saving them to a global dictionary dbObjects.

    saves DB objects for the user in a DBdict:

        - connection: the connection to the db. has the alias [connectionName]-alias
                      or the given alias name.

        - Metadata: the meta data object that holds all the documets.
        - Measurements:  documents of the measurements.old.
        - Cache:      documents of the cache.
        - Simulations:   documents of the simulations.old.

    Parameters
    ----------

    connectionName: str
            The username to register the connection under.
    mongoConfig; dict
            defines the connection to the DB.
            see connectToDatabase for details.
    alias: str
            The name of the connection.
            Used to prevent two connections with the same name.
            if None, use [connectionName]-alias.

    Returns
    -------
        dict.
        return the DBdict.
    """
    dbDict = {}
    if isinstance(mongoConfig,str):
        mongoConfig = parseConnectionString(mongoConfig)


    # One alias per connection name. Deriving it from the database name made two
    # connections to the same database name on different servers share one alias.
    alias = f"{connectionName}-alias" if alias is None else alias
    con = connectToDatabase(mongoConfig=mongoConfig,alias=alias)

    new_Metadata = type('Metadata', (DynamicDocument, MetadataFrame), {'meta': {'db_alias': alias,
                                                                                'allow_inheritance': True,
                                                                                'auto_create_indexes': True,
                                                                                'indexes': ['projectName']
                                                                                },
                                                                       '__str__' : lambda self: MetadataFrame.__str__(self)
                                                                       }
                        )

    dbDict['connection'] = con
    dbDict['Metadata'] = new_Metadata

    new_Measurements = type('Measurements', (new_Metadata,), {})
    dbDict['Measurements'] = new_Measurements

    new_Cache = type('Cache', (new_Metadata,), {})
    dbDict['Cache'] = new_Cache

    new_Simulations = type('Simulations', (new_Metadata,), {})
    dbDict['Simulations'] = new_Simulations

    dbObjects[connectionName] = dbDict

    return dbDict



def getDBObject(objectName, connectionName=None):
    """
    Returns the mongoengine object(objectName) of a given user from the global dictionary dbObjects.

    Parameters
    ----------

    objectName : str
        The name of the object to return (e.g. 'Metadata', 'Measurements', 'Cache', 'Simulations').
    connectionName : str, optional
        The connection name. If None, uses the current OS username.

    Returns
    -------
    mongoengine document class
    """
    _ensure_connections()
    connectionName = getpass.getuser() if connectionName is None else connectionName

    try:
        dbs = dbObjects[connectionName]
    except KeyError:
        allusers = ",".join([x for x in dbObjects.keys()])
        reason = "" if _connections_error is None else f" The connections were not loaded: {_connections_error}"
        raise KeyError(f"user {connectionName} not found. Must be one of: {allusers}.{reason}") from _connections_error


    try:
        ret = dbs[objectName]
    except KeyError:
        allobjs = ",".join([x for x in dbs.keys()])
        raise KeyError(f"object {objectName} not found. Must be one of: {allobjs}")

    return ret

def parseConnectionString(conStr):
    """
    Parse a connection string into a MongoDB config dictionary.

    Parameters
    ----------
    conStr : str
        Connection string in the format ``username:password@host/dbName``.

    Returns
    -------
    dict
        Dictionary with keys: ``username``, ``password``, ``dbIP``, ``dbName``.
    """
    username, password = conStr.split("@")[0].split(":")
    dbIP, dbName = conStr.split("@")[1].split("/")
    return dict(username=username,
                       password=password,
                       dbName=dbName,
                       dbIP=dbIP)


_connections_initialized = False
_connections_error = None


def _ensure_connections():
    """Initialize default MongoDB connections on first use. Safe to call multiple times."""
    global _connections_initialized, _connections_error
    if _connections_initialized:
        return
    _connections_initialized = True
    try:
        for user in getDBNamesFromJSON():
            createDBConnection(
                connectionName=user,
                mongoConfig=getMongoConfigFromJson(connectionName=user),
            )
    except Exception as error:
        # Config file missing or malformed. Kept, so that getDBObject can say
        # why there is no connection instead of only that there is none.
        _connections_error = error


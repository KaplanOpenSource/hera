"""Two connections whose databases share a name must stay two connections."""
import mongomock
import pytest
from mongoengine import connect, disconnect
from mongoengine.base import common as mongoengine_common

import hera.datalayer.document as hdoc


@pytest.fixture()
def twoServers(monkeypatch):
    """Connections 'first' and 'second': same database name, different servers."""

    def _connect(mongoConfig, alias=None):
        alias = "%s-alias" % mongoConfig["dbName"] if alias is None else alias
        disconnect(alias)
        return connect(alias=alias, db=mongoConfig["dbName"], host=mongoConfig["dbIP"],
                       mongo_client_class=mongomock.MongoClient, uuidRepresentation="standard")

    # createDBConnection registers its document classes under names every
    # connection shares; put the unit layer's own classes back afterwards.
    registry = mongoengine_common._document_registry
    registered = dict(registry)
    monkeypatch.setattr(hdoc, "connectToDatabase", _connect)
    monkeypatch.setattr(hdoc, "dbObjects", dict(hdoc.dbObjects))
    for connectionName, server in [("first", "serverOne"), ("second", "serverTwo")]:
        hdoc.createDBConnection(connectionName, dict(dbIP=server, dbName="shared",
                                                     username="u", password="p"))
    yield
    disconnect("first-alias")
    disconnect("second-alias")
    registry.clear()
    registry.update(registered)


@pytest.mark.unit
class TestConnectionsWithTheSameDatabaseName:
    def test_a_document_saved_through_one_is_not_visible_through_the_other(self, twoServers):
        hdoc.getDBObject("Measurements", "first")(projectName="P", type="t", resource="r",
                                                  dataFormat="string", desc={}).save()
        assert hdoc.getDBObject("Measurements", "first").objects.count() == 1
        assert hdoc.getDBObject("Measurements", "second").objects.count() == 0

    def test_an_explicit_alias_is_the_one_the_documents_use(self, twoServers):
        hdoc.createDBConnection("third", dict(dbIP="serverThree", dbName="shared",
                                              username="u", password="p"), alias="mine")
        try:
            assert hdoc.getDBObject("Metadata", "third")._meta["db_alias"] == "mine"
        finally:
            disconnect("mine")

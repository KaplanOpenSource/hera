import json
import os
import pydoc
import shlex
import shutil
import subprocess
import uuid
from enum import Enum, auto, unique
from pathlib import Path
from typing import Any, Union

import hermes
import numpy
import pandas

from hera.datalayer import datatypes
from hera.toolkit import abstractToolkit
from hera.utils import compareJSONS, loadJSON
from hera.utils.query import dictToMongoQuery

from ..utils.logging import get_classMethod_logger

# Default Luigi scheduler selection values, used by buildLuigiExecutionCommand below.
SCHEDULER_LOCAL = "local"
SCHEDULER_CENTRAL = "central"


def buildLuigiExecutionCommand(moduleName:str, dispatch_id:str=None, scheduler:str=SCHEDULER_LOCAL,
                               schedulerHost:str=None, schedulerPort:int=None,
                               targetTask:str="finalnode_xx_0") -> str:
    """Build the ``python3 -m luigi`` command line used to execute a workflow.

    A single definition shared by every place that runs a Hermes workflow so the
    local/central scheduler logic and the ``dispatch_id`` propagation stay consistent.

    Parameters
    ----------
    moduleName : str
        The name (without ``.py``) of the generated Luigi module to run with ``--module``.
    dispatch_id : str
        Unique identifier for this execution, passed to Luigi as ``--dispatch-id``. Luigi
        maps the task's ``dispatch_id`` Parameter to the ``--dispatch-id`` CLI flag.
    scheduler : str
        ``"local"`` (default) adds ``--local-scheduler``; ``"central"`` connects to a
        running ``luigid`` central scheduler (optionally at ``schedulerHost``/``schedulerPort``).
    schedulerHost, schedulerPort : str, int
        Optional central scheduler address. When omitted Luigi uses its defaults
        (localhost:8082). Ignored for the local scheduler.
    targetTask : str
        The terminal task that triggers the whole DAG (default ``finalnode_xx_0``).

    Returns
    -------
    str
        The full shell command.
    """
    cmd = f"python3 -m luigi --module {moduleName} {targetTask}"
    if scheduler == SCHEDULER_CENTRAL:
        if schedulerHost is not None:
            cmd += f" --scheduler-host {schedulerHost}"
        if schedulerPort is not None:
            cmd += f" --scheduler-port {schedulerPort}"
    else:
        cmd += " --local-scheduler"
    cmd += f" --dispatch-id {dispatch_id}" if scheduler == SCHEDULER_CENTRAL else ""
    return cmd


@unique
class actionModes(Enum):
    """Workflow action modes controlling which steps are executed.

    - ``ADD`` — add the workflow document to the database only.
    - ``ADDBUILD`` — add and build (generate input files).
    - ``ADDBUILDEXECUTE`` — add, build, and execute the simulation.
    """
    ADD = auto()
    ADDBUILD = auto()
    ADDBUILDEXECUTE = auto()


class hermesWorkflowToolkit(abstractToolkit):
    """
        Manages the hermes worflows:

            1. Checks if they are in the DB.
            2. create a new name to them
            3. allows simple deletion
            4. allows simple comparison.
            5. retrieve by initial name.
    """
    DESC_GROUPNAME = "groupName"
    DESC_GROUPID = "groupID"
    DESC_WORKFLOWNAME = "workflowName"
    DESC_PARAMETERS = "parameters"

    DOCTYPE_WORKFLOW = "hermesWorkflow"

    DOCKIND_CACHE = "Cache"
    DOCKIND_SIMULATIONS = "Simulations"

    def __init__(self, projectName: str, filesDirectory: str = None, toolkitName: str = "hermesWorkflowToolkit", connectionName:str|None=None):
        """
            Initializes the workflow toolkit.

        Parameters
        ----------
        projectName: str
            The project that the workflow will be used i.

        filesDirectory : str
            The directory to write all the Workflow and the outputs. default is current directory.
        """
        super().__init__(projectName=projectName,
                         filesDirectory=filesDirectory,
                         toolkitName=toolkitName,
                         connectionName=connectionName)

        # ## Create the simulationType->object map
        # self._simulationTypeMap = {
        #                 WorkflowTypes.WORKFLOW.value : "hermes.workflow",
        #                  WorkflowTypes.OF_DISPERSION.value  : "hera.simulations.openFoam.datalayer.hermesWorkflow.Workflow_Dispersion",
        #                  WorkflowTypes.OF_FLOWFIELD.value  : "hera.simulations.openFoam.datalayer.hermesWorkflow.Workflow_Flow"
        # }

    def listHermesSolverTemplates(self, solverName:str) -> pandas.DataFrame:
        """
            Returns a list of all the templates that were loaded for that specific solver.

        Parameters
        ----------
        solverName : str


        Returns
        -------

        """
        retList = []
        for doc in self.getDataSourceDocumentsList(solver=solverName):
            data = dict(doc.desc)  # ['desc'])
            retList.append(data)

        if len(retList) > 0:
            return pandas.DataFrame(retList).set_index("name")
        else:
            return pandas.DataFrame()

    def getHermesFlowTemplate(self, hermesFlowName):
        """
            Get a hermes flow template
        Parameters
        ----------
        solverName

        Returns
        -------

        """
        return self.getDataSourceData(hermesFlowName, desc__component="Flow")

    def listHermesNodesTemplates(self) -> pandas.DataFrame:
        """
            Returns a list of all the templates that were loaded for that specific solver.

        Parameters
        ----------
        solverName : str


        Returns
        -------

        """
        retList = []
        for doc in self.getDataSourceDocumentsList(desc__component="Node"):
            data = dict(doc.desc['desc'])
            data['nodeName'] = doc.desc['datasourceName']
            retList.append(data)

        if len(retList) > 0:
            return pandas.DataFrame(retList).set_index("nodeName")
        else:
            return pandas.DataFrame()

    def getHermesNodeTemplate(self, hermesNodeName):
        """
            Get a hermes flow template
        Parameters
        ----------
        solverName

        Returns
        -------

        """
        return self.getDataSourceData(hermesNodeName, desc__component="Node")

    def getHemresWorkflowFromDocument(self, documentList, returnFirst=True)->hermes.workflow|list[hermes.workflow]:
        """
            Return a hermes-workflow (or a list of hermes Workflow) to the user.

        Parameters
        ----------
        documentList : list, document
            A hera.datalayer document or a list of documents.

        returnFirst : bool
            If true, return obj of only the first iterm in the list (if it is a list).

        Returns
        -------
            hermes workflow object (or one of its derivatives).
        """
        logger = get_classMethod_logger(self, "getHemresWorkflowFromDocument")
        
        docList = documentList if isinstance(documentList, list) else [documentList]

        if returnFirst:
            if len(docList) == 0:
                logger.error("can't get first hermes workflow since documentList is empty")
            doc = docList[0]
            ret = self.getHermesWorkflowFromJSON(doc.desc['workflow'], name=doc.desc['workflowName'], resource=doc['resource'])
        else:
            ret = [self.getHermesWorkflowFromJSON(doc.desc['workflow'], name=doc.desc['workflowName'], resource=doc['resource']) for doc in
                   docList]

        return ret

    def getHermesWorkflowFromJSON(self, workflow: Union[dict, str], name=None, resource:Any=None):
        """
            Creates a hermes workflow object from the JSON that is supplied.

            The JSON can be either file name, JSON string or a dictionary.

        Parameters
        ----------
        workflow: dict,str
            The

        simulationType : str
            The type of the workflow to create.

        Returns
        -------
            hermesWorkflow object.
        """
        logger = get_classMethod_logger(self, "getHermesWorkflowFromJSON")
        # loadJSON handles multiple input types: file path, JSON string, or dict.
        workFlowJSON = loadJSON(workflow)

        # Dynamic class resolution: the 'solver' field determines which workflow
        # class to instantiate. If no solver is specified, use the generic
        # hermes.workflow base class. Otherwise, resolve a solver-specific
        # subclass (e.g. hera.simulations.openFoam.OFWorkflow.workflow_simpleFoam).
        # pydoc.locate dynamically imports and returns the class.
        ky = workFlowJSON['workflow'].get('solver', None)

        if ky is None:
            hermesWFObj = hermes.workflow
        else:
            hermesWFObj:hermes.workflow|None = pydoc.locate(f"hera.simulations.openFoam.OFWorkflow.workflow_{ky}")

        if hermesWFObj is None:
            err = f"The workflow type {ky} not found"
            logger.error(err)
            raise ValueError(err)

        return hermesWFObj(workFlowJSON, name=name, Resource_path=resource)

    def updateDocumentWorkflow(self, document, workflow):
        """Update a simulation document's workflow in the database.

        Parameters
        ----------
        document : MetadataFrame
            The simulation document to update.
        workflow : hermes.workflow
            The workflow object whose JSON will be stored.
        """
        document.desc['workflow'] = workflow.json
        document.save()


    def getHermesWorkflowFromDB(self, nameOrWorkflowFileOrJSONOrResource: Union[dict, str, list, hermes.workflow],
                                returnFirst:bool=True, **query) -> None | hermes.workflow | list[hermes.workflow]:
        """
                Retrieve Workflow from the DB as hermes.workflow objects (or its derivatives).

                If the workflow is string, use it as a name. If the workflow is dict,
                use it as a filter on the paramters

                If returnFirst is False, return a list with all the results of the query.
                else, returns a single hermesworkflow.

        Parameters
        ----------
        workflow: str, dict
            The filtering criteria. Either name, or the parameters of the flow.

        returnFirst : bool
            If true, return only the first object (if found several results in the DB)

        query: arguments
            Additional query criteria.

        Returns
        -------
            list (returnFirst is False)
            hermes workflow.
        """
        logger = get_classMethod_logger(self, "getHermesWorkflowFromDB")
        docList = self.getWorkflowListDocumentFromDB(nameOrWorkflowFileOrJSONOrResource, **query)
        if len(docList) == 0:
            logger.error("... not found. ")
            ret = None
        else:
            ret = self.getHemresWorkflowFromDocument(documentList=docList, returnFirst=returnFirst)
        return ret

    def getWorkflowDocumentByName(self,name,doctype:str=None, dockind:str="Simulations",**query):
        """
            Retrieve the simulation using only the name.

            For a more sophisticated retrieval (that tries to retrieve by group name and by the content of the workflow)  use getWorkflowDocumentFromDB
        Parameters
        ----------
        name : str
            The name of the workflow.

        doctype  : string
            document type.

        dockind  : string
            Whether the document is cachaed or Simulation.

        query : dict
            Additional criteria.

        Returns
        -------

        """
        logger = get_classMethod_logger(self, "getWorkflowDocumentFromDB")
        doctype = self.DOCTYPE_WORKFLOW if doctype is None else doctype
        # try to find it as a name
        mongo_crit = dictToMongoQuery(query)

        retrieve_func = self.getRetrieveFunction(dockind)

        logger.info(f"Searching for {name} as a name of kind {dockind}")
        docList = retrieve_func(workflowName=name, type=doctype, **mongo_crit)
        return None if len(docList) == 0 else docList[0]


    def getWorkflowDocumentFromDB(self, nameOrWorkflowFileOrJSONOrResource, doctype=None, dockind="Simulations",**query):
        """
            Tries to find item as name, workflow directory , groupname or through the resource.
            Additional queries are also applicable.

        Parameters
        ----------
        nameOrWorkflowFileOrJSONOrResource : string or dict
                The name/dict that defines the item
        doctype  : string
            document type.

        dockind  : string
            Whether the document is cachaed or Simulation.

        query : dict
            Additional criteria.
        Returns
        -------
            doc or empty list if not found.
        """
        logger = get_classMethod_logger(self, "getWorkflowDocumentFromDB")
        doctype = self.DOCTYPE_WORKFLOW if doctype is None else doctype
        mongo_crit = dictToMongoQuery(query)

        # Dynamic dispatch: retrieve from Simulations or Cache collection
        # based on dockind parameter ("Simulations" or "Cache").
        retrieve_func = self.getRetrieveFunction(dockind)

        if isinstance(nameOrWorkflowFileOrJSONOrResource, str):
            # Cascading search strategy for string inputs:
            # Try each identification method in order, stopping at first match.
            # 1) workflowName — exact name match (e.g. "flow_0001")
            logger.info(f"Searching for {nameOrWorkflowFileOrJSONOrResource} as a name of kind {dockind}")
            docList = retrieve_func(workflowName=nameOrWorkflowFileOrJSONOrResource, type=doctype, **mongo_crit)
            if len(docList) == 0:
                # 2) resource — match by file/directory path
                logger.info(f"Searching for {nameOrWorkflowFileOrJSONOrResource} as a resource of kind {dockind}.")
                docList = retrieve_func(resource=nameOrWorkflowFileOrJSONOrResource, type=doctype, **mongo_crit)
                if len(docList) == 0:
                    # 3) groupName — match all workflows in a group (e.g. "flow")
                    logger.info(
                        f"Searching for {nameOrWorkflowFileOrJSONOrResource} as a workflow group of kind {dockind}.")
                    docList = retrieve_func(groupName=nameOrWorkflowFileOrJSONOrResource, type=doctype, **mongo_crit)
                    if len(docList) == 0:
                        # 4) JSON content — try to parse string as JSON file path
                        # or JSON string, extract parameters, and query by parameter values.
                        # This enables finding a workflow by its content rather than name.
                        logger.info("... not found. Try to query as a json. ")
                        try:
                            jsn = loadJSON(nameOrWorkflowFileOrJSONOrResource)
                            wf = self.getHermesWorkflowFromJSON(jsn, resource=nameOrWorkflowFileOrJSONOrResource)
                            docList = self._get_workflow_documents_by_parameters(retrieve_func, wf.parametersJSON, **mongo_crit)
                        except ValueError as e:

                            # logger.debug(f"Searching for {nameOrWorkflowFileOrJSONOrResource} as a file.")
                            # if os.path.isfile(nameOrWorkflowFileOrJSONOrResource):
                            #     from ..datalayer.document import nonDBMetadataFrame
                            #     workflowName = os.path.basename(nameOrWorkflowFileOrJSONOrResource).split(".")[0]
                            #     grpTuple = workflowName.split("_")
                            #     groupName = grpTuple[0]
                            #     groupID = grpTuple[1] if len(grpTuple) > 1 else 0
                            #     hermesWF = self.getHermesWorkflowFromJSON(nameOrWorkflowFileOrJSONOrResource)
                            #     res = nonDBMetadataFrame(data=None,
                            #                              projecName=self.projectName,
                            #                              resource=os.path.join(self.FilesDirectory,
                            #                                                    nameOrWorkflowFileOrJSONOrResource),
                            #                              dataFormat=datatypes.STRING,
                            #                              type=self.DOCTYPE_WORKFLOW,
                            #                              groupName=groupName,
                            #                              groupID=groupID,
                            #                              workflowName=workflowName,
                            #                              workflowType=hermesWF.workflowType,
                            #                              workflow=hermesWF.json,
                            #                              parameters=hermesWF.parametersJSON
                            #                              )
                            #     docList = [res]
                            # else:
                            err = f"Error {e} when trying to load as JSON."
                            logger.error(err)
                            docList = []
                        except IsADirectoryError:
                            logger.debug("not found")
                            docList = []
                    else:
                        logger.info("... Found it as workflow group ")
                else:
                    logger.info("... Found it as resource ")
            else:
                logger.info("... Found it as name")

        elif isinstance(nameOrWorkflowFileOrJSONOrResource, dict) or isinstance(nameOrWorkflowFileOrJSONOrResource,
                                                                                hermes.workflow):
            if isinstance(nameOrWorkflowFileOrJSONOrResource, hermes.workflow):
                qryDict = nameOrWorkflowFileOrJSONOrResource.parametersJSON
            else:
                wrkflw = self.getHermesWorkflowFromJSON(nameOrWorkflowFileOrJSONOrResource)
                qryDict = wrkflw.parametersJSON

            logger.debug(f"Searching for {qryDict} using parameters")
            docList = self._get_workflow_documents_by_parameters(retrieve_func, qryDict, **mongo_crit)
        else:
            docList = []

        return docList


    def getWorkflowListDocumentFromDB(self, nameOrWorkflowFileOrJSONOrResource: Union[dict, str, list, hermes.workflow],
                                      **query):
        """
            Returns the simulation document from the DB.
            The nameOrWorkflowFileOrJSONOrResource can be either group name

            Identify the simulation from :
             - Resource (thedirectory name)
             - Simulation name
             - Its workflow
             - workfolow dict.

            Return the first item that was found.

        Parameters
        ----------
        nameOrWorkflowFileOrJSONOrResource: str, dict

        Can be
             - Resource (thedirectory name)
             - Simulation name
             - Its workflow
             - workfolow dict.

        query : dict
            Additional query cireteria to the DB.

        Returns
        -------
            A document, or None if not found. .
        """

        if isinstance(nameOrWorkflowFileOrJSONOrResource, list):
            docList = []
            for simulationItem in nameOrWorkflowFileOrJSONOrResource:
                docList += self.getWorkflowDocumentFromDB(simulationItem)
        else:
            docList = self.getWorkflowDocumentFromDB(nameOrWorkflowFileOrJSONOrResource)

        return docList

    def getWorkflowListOfSolvers(self, solverName: str, **query):
        """
            Returns all the documents of the requested solver.

        Parameters
        ----------
        solverName : str
            The name of the solver
        query : param-list
            Additional query

        Returns
        -------
            list of documnts.
        """
        return self.getSimulationsDocuments(solver=solverName, type=self.DOCTYPE_WORKFLOW, **query)

    def getWorkflowDocumentsInGroup(self, groupName: str, **kwargs):
        """
            Return a list of all the simulations.old with the name as a prefic, and of the requested simuationType.
            Returns the list of the documents.

            If the simuationType is None use the default simuationType (WORKFLOW).

        Parameters
        ----------

        groupName : str
            The prefix name of all the runs.

        simulationType : str [optional]
            The type of the workflow.
            if None, return all.

        kwargs: additional filtering criteria.
                Use mongodb criteria.

        Returns
        -------
            list of mongo documents.

        """
        return self.getSimulationsDocuments(groupName=groupName, type=self.DOCTYPE_WORKFLOW, **kwargs)

    def findAvailableName(self, simulationGroup: str, **kwargs):
        """
            Finds the next availabe name of that prefix. The available name is the maximal ID + 1.

            we assume that the name of each run is:
                <prefix name>_<id>.


        Parameters
        ----------
        simulationGroup : str
            The simulation group

        simulationType : str
            The type of the workflow.

        **kwargs : dict
                additional fileters.
                Note that these should be the full path of the parameter in the JSON.

        Returns
        -------
            int,str
            The new ID,
            The name.
        """
        newID = self.getCounterAndAdd(f"simulations_{simulationGroup}")
        return newID, self.getworkFlowName(simulationGroup, newID)

    @staticmethod
    def getworkFlowName(baseName, flowID):
        """
            Returns the name of the flow field from the base and the
            flow id.

            The name is <base>_<id>
            where <id> is padded.

        Parameters
        ----------
        baseName : str
                The base name
        flowID: int
                the id of the name.

        Returns
        -------

        """
        formatted_number = "{0:04d}".format(flowID)
        return f"{baseName}_{formatted_number}"
    
    @staticmethod
    def splitWorkflowName(workflow_name:str):
        """splits workflow name into base name and the flow id.

        Returns
        -------
        base name and the flow id, both as strings

        """
        if "_" in workflow_name:
            split_name = workflow_name.split("_")
            return "".join(split_name[:-1]), split_name[-1]
        return workflow_name, None

    @staticmethod
    def isInFolder(base_path, test_path):
        base_path = Path(base_path).expanduser().resolve()
        test_path = Path(test_path).expanduser().resolve()
        return test_path.is_relative_to(base_path)
        

    def addWorkflowFileInGroup(self,workflowFilePath, write_file=False):
        """adds the workflow to the database and assigning group based on the name
        
        Parameters
        ----------
        workflowFilePath : str
        write_file : bool
        
        Returns
        -------

        """
        get_classMethod_logger(self, "addWorkflowFileInGroup")

        workflowFileName = os.path.basename(workflowFilePath)
        workflowName = os.path.splitext(workflowFileName)[0]
        if not self.isInFolder(self.FilesDirectory, workflowFilePath):
            raise ValueError(f"{os.path.abspath(workflowFilePath)} is not in {self.FilesDirectory}")
        doc = self.getWorkflowDocumentByName(workflowName)
        
        if doc is None:
            doc = self.addWorkflowToGroup(workflowFilePath, self.splitWorkflowName(workflowName)[0], writeWorkflowToFile=write_file, resource=workflowFilePath)
        return doc


    def addWorkflowToGroup(self, workflowJSON: str, groupName: str, writeWorkflowToFile:bool=False, resource=None):
        """
            Adds the workflow to the database, or updates an existing document.

            If the fullName is true:
                The groupOrFullName is the name of the simulation.
                Hence, try to get the name from the DB. If the document exists update it with the
                new data if the overwrite is True.
                If the record is not in the DB, aadd it with that name.

            If the fullName is False:
                Check if the workflow is in the DB. If it is not,
                generate a new name with the counter and add it.


        Parameters
        ----------
        workflowJSON : str
            The file name that contains the workflow.

        groupName : str
            The group to assign the workflow to.

        fullName: str
            `Treat the groupOrFullName as a full name if True.

        overwrite : bool
            If true, then update the json workflow in the document if it exists.

        writeWorkflowToFile : bool
            If true, then write the JSON file to the disk.

        Returns
        -------
            The document of the new workflow.
        """
        logger = get_classMethod_logger(self, "addWorkflowToGroup")

        # Idempotent add: first check if this exact workflow already exists
        # in the DB (matched by its parameter values). If found, return the
        # existing document without creating a duplicate.
        workflowData = loadJSON(workflowJSON)
        docList = self.getWorkflowDocumentFromDB(workflowData)
        if len(docList) > 0:
            logger.info("...Found. Returning the document.")
            doc = docList[0]
        else:
            # New workflow: generate a unique name using the group counter.
            # Naming convention: <groupName>_<padded_id> (e.g. "flow_0001").
            # The counter is per-group, stored in the project config.
            logger.info("...Not Found, adding the input to the DB")
            groupID = self.getCounterAndAdd(groupName)
            workflowName = self.getworkFlowName(groupName, groupID)
            resource = os.path.abspath(resource) if resource else (os.path.join(self.FilesDirectory, workflowName) + ".json")
            hermesWF = hermes.workflow(workflowData, Resource_path=resource)
            # Store the full workflow JSON; its parameters are rebuilt from it on demand.
            doc = self.addSimulationsDocument(resource=resource,
                                              dataFormat=datatypes.STRING,
                                              type=self.DOCTYPE_WORKFLOW,
                                              desc=dict(
                                                  groupName=groupName,
                                                  groupID=groupID,
                                                  workflowName=workflowName,
                                                  solver=hermesWF.solver,
                                                  workflow=hermesWF.json)
                                              )

        if writeWorkflowToFile:
            workflowName = self.getworkFlowName(doc.desc['groupName'], doc.desc['groupID'])
            resource = os.path.abspath(resource) if resource else (os.path.join(self.FilesDirectory, workflowName) + ".json")
            hermesWF = hermes.workflow(doc.desc['workflow'], WD_path=self.FilesDirectory, Resource_path=resource)
            with open(os.path.join(resource), "w") as outFile:
                json.dump(hermesWF.json, outFile, indent=4)


        return doc


    def executeWorkflowFromDB(self, nameOrWorkflowFileOrJSONOrResource,
                              scheduler=SCHEDULER_LOCAL, schedulerHost=None,
                              schedulerPort=None, dispatch_id=None, stdout=None, stderr=None):
        """
            Building and Executing the workflow.

            Note that it is only executing the workflow.
            For OpenFOAM simulations, use the runOFSimulation method that will build the case
            and then run it.

            Note the procedure removes the [name]_targetFiles

        Parameters
        ----------
                nameOrWorkflowFileOrJSONOrResource: str, dict

        Can be
             - Resource (thedirectory name)
             - Simulation name
             - Its workflow
             - workfolow dict.

        scheduler : str [default = "local"]
            Which Luigi scheduler to use. ``"local"`` runs with ``--local-scheduler``
            (no separate process). ``"central"`` connects to a running ``luigid``.

        schedulerHost, schedulerPort : str, int [default = None]
            Optional central scheduler address (only used when scheduler == "central").
            When omitted Luigi uses its defaults (localhost:8082).

        dispatch_id : str [default = None]
            Unique identifier for this execution, propagated to every Luigi node so the
            central scheduler can tell distinct runs apart. When None a fresh uuid4 is
            generated.

        Returns
        -------
            str
                The dispatch_id used for the execution (generated if not supplied), so
                callers can correlate the run with the central scheduler.
        """
        logger = get_classMethod_logger(self, "executeWorkflow")
        docList = self.getWorkflowListDocumentFromDB(nameOrWorkflowFileOrJSONOrResource)

        dispatch_id = dispatch_id or uuid.uuid4().hex
        logger.info(f"Executing with scheduler='{scheduler}' dispatch_id='{dispatch_id}'")

        for doc in docList:
            # Steps 1-4: rebuild, build, write and clean target files (no execution).
            pythonFileName, workflowName, _targetFilesDir = self.prepareWorkflowRunFromDoc(doc)

            # Step 5: Execute the Luigi pipeline via command line.
            # 'finalnode_xx_0' is the terminal task that triggers the full DAG.
            # The dispatch_id makes each run unique so the (optional) central scheduler
            # does not deduplicate distinct executions of the same workflow.
            pythonPath = os.path.join(self.FilesDirectory, f"{workflowName}")
            executionStr = buildLuigiExecutionCommand(os.path.basename(pythonPath),
                                                      scheduler=scheduler,
                                                      schedulerHost=schedulerHost,
                                                      schedulerPort=schedulerPort)
            logger.debug(executionStr)
            subprocess.run(shlex.split(executionStr), stdout=stdout, stderr=stderr, check=True)

            # Step 6: Clean up the generated Python module (the workflow JSON stays).
            logger.info(f"Cleaning the executer python for {workflowName}")
            os.remove(pythonFileName)

        return dispatch_id

    def prepareWorkflowRunFromDoc(self, doc):
        """Build a saved workflow document into a runnable Luigi module on disk.

            Runs the pre-execution steps shared by every workflow runner: rebuild the
            hermes workflow object from the stored JSON, build it into a Luigi task
            module, write the workflow JSON and the generated Python module to disk,
            and clear any previous Luigi target files so the run starts from scratch.

            This does NOT execute the workflow; the caller runs the returned module.

        Parameters
        ----------
        doc : Simulations document
            One saved-workflow document (as returned by getWorkflowListDocumentFromDB).
            Only doc.desc['workflow'], doc.desc['workflowName'] and doc['resource'] are used.

        Returns
        -------
            (str, str, str)
                The path of the generated Python module (<FilesDirectory>/<name>.py),
                the workflow name, and the target-files directory
                (<FilesDirectory>/<name>_targetFiles) that holds the task outputs.
        """
        logger = get_classMethod_logger(self, "prepareWorkflowRunFromDoc")
        workflowJSON = doc.desc['workflow']
        workflowName = doc.desc['workflowName']
        logger.info(f"Processing {workflowName}")

        # Step 1: Reconstruct the hermes workflow object from the stored JSON.
        # The workflow class is resolved dynamically via pydoc.locate based on
        # the 'solver' field (generic hermes.workflow or solver-specific subclass).
        hermesWF = self.getHermesWorkflowFromJSON(workflowJSON, name=workflowName, resource=doc['resource'])

        # Step 2: Build the workflow into a Luigi task DAG.
        # hermes.build() traverses the workflow node tree, wraps each node in a
        # Luigi task, and returns the Python source code for the task module.
        logger.info(f"Building and executing the workflow {workflowName}")
        build = hermesWF.build(buildername=hermes.workflow.BUILDER_LUIGI)

        # Step 3: Write the workflow JSON and generated Python module to disk.
        # The JSON is written to the resource path; the Python module contains
        # the Luigi task definitions that will be executed.
        logger.info(f"Writing the workflow and the executer python {workflowName}")
        wfFileName = hermesWF.Resource_path
        hermesWF.write(wfFileName)

        pythonFileName = os.path.join(self.FilesDirectory, f"{workflowName}.py")
        with open(pythonFileName, "w") as outFile:
            outFile.write(build)

            # Step 4: Clean previous execution artifacts (Luigi target files).
            # Luigi uses target files to track task completion. Removing them
            # forces all tasks to re-execute from scratch.
            logger.debug("Removing the targetfiles and execute")
            executionfileDir = os.path.join(self.FilesDirectory, f"{workflowName}_targetFiles")
            shutil.rmtree(executionfileDir, ignore_errors=True)

        return pythonFileName, workflowName, executionfileDir
    

    def compareWorkflowObj(self,
                           workflowList,
                           longFormat: bool = False):
        """
            Compares the parameters of the Workflow to each other.


        Parameters
        ----------
        workflowList : list of hermes workflow objects
                The list of Workflow to compare.
        Returns
        -------

        """
        return compareJSONS(**dict([(wf.name, wf.parametersJSON) for wf in workflowList]),
                            longFormat=longFormat,changeDotToUnderscore=True)


    def compareWorkflows(self,
                         Workflow: Union[list, str],
                         longFormat: bool = False,
                         transpose: bool = False) -> Union[dict, pandas.DataFrame]:
        """
            Compares two or more hermes Workflow.

        Parameters
        ----------
        Workflow : str,list
                A single input uses it as a group name,
                a list is the list of Workflow names to compare.

        diffParams: bool
                If true display only differences.

        JSON: bool
                If true, return the results as a JSON and not pandas.DataFrame.

        Returns
        -------
            pandas.DataFrame, json (depends on the input flags).
            Return the differences between the parametrs of the requested Workflow.
        """
        logger = get_classMethod_logger(self, "compareWorkflow")
        if Workflow is None:
            raise NotImplementedError("compare() requires the 'hermes' library, which is nor installed")
        logger.info("--- Start ---")

        workflowList = []
        for workflowName in numpy.atleast_1d(Workflow):
            simulationList = self.getWorkflowListDocumentFromDB(workflowName)
            if len(simulationList) == 0:
                if os.path.isfile(workflowName):
                    workflowList.append(self.getHermesWorkflowFromJSON(workflowName, name=workflowName))
                else:
                    err = f"Cannog find simulations for {workflowName}"
                    logger.error(err)
            else:
                groupworkflowList = [hermes.workflow(simulationDoc['desc']['workflow'], WD_path=self.FilesDirectory,
                                              name=simulationDoc.desc[self.DESC_WORKFLOWNAME], resource=simulationDoc['resource']) for simulationDoc in
                                     simulationList]
                workflowList += groupworkflowList

        res = self.compareWorkflowObj(workflowList, longFormat=longFormat)

        return res.T if transpose else res


    def compareWorkflowInGroup(self, workflowGroup, longFormat=False, transpose=False):
        """
            Compares all the Workflow in the group name

            Each parameter that has different value across the workgroup is in the row, each simulation
            is in the column.

        Parameters
        ----------
        workflowGroup : str
            The group name.
        longFormat : bool
            If True, return the results in long format rather than in a wide table.
        transpose : bool
            If True return the simulation names as rows

        Returns
        -------
            Pandas with the difference in the parameter names.
        """
        simulationList = self.getWorkflowDocumentsInGroup(groupName=workflowGroup)
        workflowList = [hermes.workflow(simulationDoc['desc']['workflow'], WD_path=self.FilesDirectory,
                                 name=simulationDoc.desc[self.DESC_WORKFLOWNAME], resource=simulationDoc['resource']) for simulationDoc in simulationList]
        if len(workflowList) == 0:
            ret = None
        else:
            res = self.compareWorkflowObj(workflowList, longFormat=longFormat).T
            ret =  res.T if transpose else res

        return ret

    def getWorkflowCaseDirectory(self, doc):
        """
            The directory in which the workflow of the document builds and runs its case.

            The resource of a workflow document is its JSON file, and the case is the
            directory named after the workflow next to it. Documents written before the
            resource became the JSON file hold the case directory itself.

        Parameters
        ----------
        doc : Simulations document
            A saved-workflow document.

        Returns
        -------
            str
        """
        resource = doc.resource
        if not resource.endswith(".json"):
            return resource
        return os.path.join(os.path.dirname(resource), doc.desc[self.DESC_WORKFLOWNAME])

    def deleteWorkflowInGroup(self,workflowGroup,deepDelete=False,resetCounter=True, exclude=[]):
        """
            Deletes all the workflows in the group.
        Parameters
        ----------
        workflowGroup : str
            The name of the workgroup.

        deepDelete: bool [default = False]
            If true, delete the resources.

        resetCounter : bool [default = True]
            Reset the counter of the group to 1.

        Returns
        -------

        """
        simulationList = self.getWorkflowDocumentsInGroup(groupName=workflowGroup)
        for doc in simulationList:
            if doc['desc']['workflowName'] in exclude:
                continue
            if deepDelete:
                caseDirectory = self.getWorkflowCaseDirectory(doc)
                if os.path.isdir(caseDirectory):
                    shutil.rmtree(caseDirectory)
                if os.path.isfile(doc.resource):
                    os.remove(doc.resource)

            doc.delete()

        if resetCounter:
            self.setCounter(counterName=workflowGroup)




    def _get_workflow_documents_by_parameters(self, retrieve_func, parameters, **mongo_crit):
        """The workflow documents whose parameters equal ``parameters``.

        The documents no longer store their parameters (7731cab0), so they are
        rebuilt from each document's workflow JSON and compared here.
        """
        # Scans every workflow document of this kind. If that gets slow, store a hash of the parameters in desc.
        return [doc for doc in retrieve_func(type=self.DOCTYPE_WORKFLOW, **mongo_crit)
                if self.getParamsFromDoc(doc) == parameters]

    def getParamsFromDoc(self, doc):
        """Retrieve parameters from a workflow document by extrapolating them from the JSON."""
        wf = self.getHemresWorkflowFromDocument(doc)
        return wf.parametersJSON

    def listWorkflows(self,
                      workflowGroup: str,
                      listNodes: bool = False,
                      listParameters: bool = False) -> Union[pandas.DataFrame, dict]:
        """
            Lists all the simulations in the simulation group (of this project).

            Allows additional filters using the simulationType.

            If parameters is not None, return the list of parameters.
            return the parameters of all the nodes if the paraleters is an empty List, or the requested parameters.
            The default behaviour is to return only the parameters that are different from each other, unless allParams
            is True.

            The output is either pandas.DataFrame (if jsonFormat is False) or a JSON (if JSON is True).

        Parameters
        ----------
        workflowGroup : str
            The name of the group

        parametersOfNodes  : list[str]
            If None, just return the names of the simulations.old. Otherwise add the parameters from the requested nodes.

        allParams: bool
            If true, list all the parameters and not just the parameters that were different between the simulations.old.
        jsonFormat: bool
            If true, return JSON and not a normalized pandas.DataFrame.

        Returns
        -------
            dict
            A list of the simulations.old and their values.

        """
        simulationList = self.getWorkflowDocumentsInGroup(groupName=workflowGroup)
        ret = []
        for simdoc in simulationList:
            val = dict(workflowName=simdoc['desc']['workflowName'])

            if listNodes:
                val['nodes'] = simdoc['desc']['workflow']['workflow']['nodeList']

            if listParameters:
                val['parameters'] = self.getParamsFromDoc(simdoc)

            ret.append(val)

        return ret


    def listGroups(self, solver=None, workflowName=True):
        """
            Lists all the simulation groups of the current project.

        Parameters
        ----------

        solver : str
                    The name of the solver of this workflow.
                    If None, print all of them.

        workflowName : bool
                    if true, also lists all the simulations in that group.

        Returns
        -------

        """
        logger = get_classMethod_logger(self, "listGroups")
        qry = dict(type=self.DOCTYPE_WORKFLOW)
        logger.info("Getting the groups in the project.")
        if solver is not None:
            logger.info(f"....Using solver {solver}")
            qry['solver'] = solver

        docLists = self.getSimulationsDocuments(**qry)
        if len(docLists) == 0:
            logger.info(f"There are no workflow-groups in project {self.projectName}")
        else:
            data = pandas.DataFrame([dict(solver=doc['desc']['solver'], workflowName=doc['desc']['workflowName'],
                                          groupName=doc['desc']['groupName']) for doc in docLists])

            for (solverType, groupName), grpdata in data.groupby(["solver", "groupName"]):
                ttl = f"{solverType}"
                print(ttl)
                print("-" * (len(ttl)))
                print(f"\t* {groupName}")
                if workflowName:
                    for simName in grpdata.workflowName.unique():
                        print(f"\t\t + {simName}")


    def workflowTable(self, workflowGroup, longFormat=False, transpose=False):
        """
            Compares all the Workflow in the group name

            Each parameter that has different value across the workgroup is in the row, each simulation
            is in the column.

            Identical to the method compareWorkflowInGroup.

        Parameters
        ----------
        workflowGroup : str
            The group name.
        longFormat : bool
            If True, return the results in long format rather than in a wide table.
        transpose : bool
            If True return the simulation names as rows

        Returns
        -------
            Pandas with the difference in the parameter names.
        """

        return self.compareWorkflowInGroup(workflowGroup, longFormat, transpose)

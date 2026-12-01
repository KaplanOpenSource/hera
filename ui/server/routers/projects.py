"""The project entrypoints: the list, folders, one project, its files, toolkits, create, delete, export, load, notebooks.

Named routes replacing the project `/exec` calls the UI used to assemble in the
browser. See plans/ui/client/ENTRYPOINTS_PROJECTS_STEPS.md.
"""
import io

from fastapi import APIRouter, HTTPException, Request, Response
from fastapi.encoders import jsonable_encoder

from api_models import CreateProjectPayload, DeleteProjectPayload, DetectNotebooksPayload, ExportProjectPayload
from dependencies import warmup
from project_api.project_api import DEFAULT_PROJECT, ProjectApi
from project_api.project_files import ProjectFiles
from project_api.toolkit_documents import toolkit_documents

router = APIRouter(prefix="/project")


def _require_ready() -> None:
    """Every route here reaches hera, so none of them can answer while warming."""
    if not warmup.ready:
        raise HTTPException(status_code=503, detail="WARMING_UP")


def _open_project(projectName: str) -> ProjectApi:
    """The project the request names, refusing one the database does not have."""
    _require_ready()
    if not projectName:
        raise HTTPException(status_code=400, detail="no project name given")
    project = ProjectApi(projectName)
    if not project.exists():
        raise HTTPException(status_code=404, detail=f"no such project: {projectName}")
    return project


@router.get("/names")
def names() -> dict:
    """The project list, the default project first. See ``ProjectApi.names``."""
    _require_ready()
    return {"projects": ProjectApi.names()}


@router.get("/folders")
def folders() -> dict:
    """Every project's name and files folder. See ``ProjectApi.folders``."""
    _require_ready()
    return {"projects": ProjectApi.folders()}


@router.get("/documents")
def documents(projectName: str) -> dict:
    """One project and its documents. See ``ProjectApi.documents``."""
    project = _open_project(projectName)
    return jsonable_encoder({"project": project.documents()})


@router.get("/files")
def files(projectName: str, path: str = "") -> dict:
    """The files and folders at a path inside the project's files directory."""
    project = _open_project(projectName)
    return {"files": ProjectFiles(project.files_directory()).list(path)}


@router.get("/toolkits")
def toolkits() -> dict:
    """The toolkit documents. See ``project_api.toolkit_documents``."""
    _require_ready()
    return jsonable_encoder({"toolkitDocs": toolkit_documents()})


@router.post("/create")
def create(payload: CreateProjectPayload) -> dict:
    """Create the project, register the notebooks already in its files directory."""
    _require_ready()
    projectName = payload.projectName.strip()
    if not projectName:
        raise HTTPException(status_code=400, detail="no project name given")
    project = ProjectApi(projectName)
    filesDirectory = project.create(payload.filesDirectory, payload.loadRepositories)
    addedNotebooks = project.detect_notebooks(filesDirectory)
    # The list and the project itself, so creating costs one call: the client
    # shows the new project without loading it again.
    return jsonable_encoder({
        "projects": ProjectApi.names(),
        "project": project.documents(),
        "addedNotebooks": addedNotebooks,
    })


@router.post("/delete")
def delete(payload: DeleteProjectPayload) -> dict:
    """Delete the project, and answer with the project list that is left."""
    project = _open_project(payload.projectName)
    project.delete(payload.deleteFiles)
    # Never answer as if it went when it did not: the client would show a list
    # with a project in it that the user just deleted.
    if project.exists():
        raise HTTPException(
            status_code=500,
            detail=f"{payload.projectName} is still in the project list after deleting it")
    remaining = ProjectApi.names()
    nextProject = None
    if remaining:
        nextProject = ProjectApi(remaining[0]["name"]).documents()
    return jsonable_encoder({"projects": remaining, "project": nextProject})


@router.post("/export")
def export(payload: ExportProjectPayload) -> Response:
    """The project's records as a zip download. Data files on disk are not in it."""
    project = _open_project(payload.projectName)
    # hera only warns and writes nothing for the default project.
    if payload.projectName == DEFAULT_PROJECT:
        raise HTTPException(status_code=400, detail="the default project cannot be exported")
    return Response(
        content=project.export(),
        media_type="application/octet-stream",
        headers={"Content-Disposition": f'attachment; filename="{payload.projectName}.zip"'})


@router.post("/load")
async def load(request: Request) -> dict:
    """Load an exported zip, sent as the raw body, under ?projectName= or the name in the zip."""
    _require_ready()
    buffer = io.BytesIO(await request.body())
    name = ProjectApi.name_in_zip(buffer)
    if not name:
        raise HTTPException(status_code=400, detail="not a project export zip")
    params = request.query_params
    if "projectName" in params:
        name = params["projectName"].strip()
    if not name:
        raise HTTPException(status_code=400, detail="no project name given")
    project = ProjectApi(name)
    if project.exists():
        raise HTTPException(status_code=409, detail=f"a project named {name} already exists")
    project.load(buffer)
    files_directory = params.get("filesDirectory")
    if files_directory:
        project.set_files_directory(files_directory)
    return jsonable_encoder({"projects": ProjectApi.names(), "project": project.documents()})


@router.post("/detectNotebooks")
def detect(payload: DetectNotebooksPayload) -> dict:
    """Register the notebooks under the project's files directory that are untracked."""
    project = _open_project(payload.projectName)
    if not payload.filesDirectory:
        raise HTTPException(status_code=400, detail="the project has no files directory")
    addedNotebooks = project.detect_notebooks(payload.filesDirectory)
    return jsonable_encoder({
        "project": project.documents(),
        "addedNotebooks": addedNotebooks,
    })

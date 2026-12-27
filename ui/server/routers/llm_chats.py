"""The saved LLM chats of a project: list, read, write and delete, one file per chat."""
from fastapi import APIRouter, HTTPException

from api_models import LlmChatFile
from dependencies import warmup
from project_api.project_api import ProjectApi
from project_api.project_chats import ProjectChats

router = APIRouter(prefix="/llm/chats")


def _project_chats(projectName: str) -> ProjectChats:
    """The chats of the named project, refusing one the database does not have."""
    # Finding the files folder reaches hera, so it must be warm.
    if not warmup.ready:
        raise HTTPException(status_code=503, detail="WARMING_UP")
    project = ProjectApi(projectName)
    if not project.exists():
        raise HTTPException(status_code=404, detail=f"no such project: {projectName}")
    return ProjectChats(project.files_directory(), projectName)


def _check_chat_id(chatId: str) -> None:
    if not ProjectChats.is_chat_id(chatId):
        raise HTTPException(status_code=400, detail=f"bad chat id: {chatId}")


@router.get("/{projectName}")
def list_chats(projectName: str) -> dict:
    """The saved chats, newest first, and whether the project can save chats."""
    chats = _project_chats(projectName)
    return {"canSave": chats.can_save(), "chats": chats.summaries()}


@router.get("/{projectName}/{chatId}")
def read_chat(projectName: str, chatId: str) -> dict:
    """One saved chat as {"turns": [...]}."""
    _check_chat_id(chatId)
    chat = _project_chats(projectName).read(chatId)
    if chat is None:
        raise HTTPException(status_code=404, detail=f"no such chat: {chatId}")
    return chat


@router.put("/{projectName}/{chatId}")
def write_chat(projectName: str, chatId: str, payload: LlmChatFile) -> dict:
    """Write the whole chat, creating or replacing its file."""
    _check_chat_id(chatId)
    chats = _project_chats(projectName)
    if not chats.can_save():
        raise HTTPException(status_code=409, detail=f"project cannot save chats: {projectName}")
    chats.write(chatId, payload.turns)
    return {"chatId": chatId}


@router.delete("/{projectName}/{chatId}")
def delete_chat(projectName: str, chatId: str) -> dict:
    """Remove the chat file."""
    _check_chat_id(chatId)
    if not _project_chats(projectName).delete(chatId):
        raise HTTPException(status_code=404, detail=f"no such chat: {chatId}")
    return {"chatId": chatId}

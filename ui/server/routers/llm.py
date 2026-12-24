"""The LLM status (Ollama, model download, RAG up), and the RAG chat for the chat tab."""
from fastapi import APIRouter, HTTPException
from fastapi.responses import StreamingResponse

from api_models import LlmChatPayload
from dependencies import llm_download, rag_chat, rag_health, warmup
from project_api.project_api import ProjectApi
from project_summary import ProjectSummary
from rag_chat import NDJSON

router = APIRouter()


@router.get("/llm/status")
def llm_status() -> dict:
    """Checks Ollama again unless the model is ready or downloading, then answers the state."""
    llm_download.refresh()
    return {**llm_download.status(), "rag": rag_health.status()}


@router.post("/llm/chat")
def llm_chat(payload: LlmChatPayload) -> StreamingResponse:
    """Streams the doc pieces that match the question, then the LLM answer word by word."""
    project = None
    if payload.projectName:
        # Reading the project reaches hera, so it must be warm.
        if not warmup.ready:
            raise HTTPException(status_code=503, detail="WARMING_UP")
        project = ProjectSummary(ProjectApi(payload.projectName).documents()).text()
    history = [pair.model_dump() for pair in payload.history]
    return StreamingResponse(rag_chat.stream(payload.question, payload.llm, project, history), media_type=NDJSON)

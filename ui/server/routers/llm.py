"""The LLM status (Ollama, model download, RAG up), and the RAG chat for the chat tab."""
from fastapi import APIRouter
from fastapi.responses import StreamingResponse

from api_models import LlmChatPayload
from dependencies import llm_download, rag_chat, rag_health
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
    return StreamingResponse(rag_chat.stream(payload.question, payload.llm), media_type=NDJSON)

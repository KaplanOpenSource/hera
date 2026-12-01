"""The LLM status (Ollama, model download, RAG up), and the RAG search for the chat tab."""
from fastapi import APIRouter

from api_models import LlmSearchPayload
from dependencies import llm_download, rag_health, rag_search

router = APIRouter()


@router.get("/llm/status")
def llm_status() -> dict:
    """Checks Ollama again unless the model is ready or downloading, then answers the state."""
    llm_download.refresh()
    return {**llm_download.status(), "rag": rag_health.status()}


@router.post("/llm/search")
def llm_search(payload: LlmSearchPayload) -> dict:
    """The doc pieces that match the question, from the RAG with no LLM."""
    return rag_search.search(payload.question)

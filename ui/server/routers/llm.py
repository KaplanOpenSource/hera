"""The LLM status: is Ollama there, is the model downloaded, how far the download got."""
from fastapi import APIRouter

from dependencies import llm_download

router = APIRouter()


@router.get("/llm/status")
def llm_status() -> dict:
    """Checks Ollama again unless the model is ready or downloading, then answers the state."""
    llm_download.refresh()
    return llm_download.status()

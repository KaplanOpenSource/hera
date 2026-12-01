"""Objects the routers share, created once for the process."""
from hera_warmup import HeraWarmup
from llm_download import LlmDownload
from rag_health import RagHealth
from rag_search import RagSearch
from workflow_runner import WorkflowRunner

# True once hera finished its slow imports; every route that reaches hera waits for it.
warmup = HeraWarmup()

# Starts, polls and stops workflow runs; the server allows one at a time.
workflow_runner = WorkflowRunner()

# Checks Ollama for the LLM and downloads it when missing.
llm_download = LlmDownload()

# Asks the RAG whether it is up; None when RAG_API_URL is not set.
rag_health = RagHealth()

# Asks the RAG for the doc pieces that match a question.
rag_search = RagSearch()

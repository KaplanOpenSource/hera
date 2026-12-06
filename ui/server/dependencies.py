"""Objects the routers share, created once for the process."""
from hera_warmup import HeraWarmup
from llm_download import LlmDownload
from rag_health import RagHealth
from rag_chat import RagChat
from workflow_runner import WorkflowRunner

# True once hera finished its slow imports; every route that reaches hera waits for it.
warmup = HeraWarmup()

# Starts, polls and stops workflow runs; the server allows one at a time.
workflow_runner = WorkflowRunner()

# Checks Ollama for the LLM and downloads it when missing.
llm_download = LlmDownload()

# Asks the RAG whether it is up; None when RAG_API_URL is not set.
rag_health = RagHealth()

# Streams the RAG's doc pieces and LLM answer for a question.
rag_chat = RagChat()

# LLM chat - Phase 3 plan (add the project details)

Issue: #543. Part of `plans/ui/LLM_CHAT_STEP1_PLAN.md`. Main plan: `plans/ui/LLM_CHAT_PLAN.md`.

Goal: the LLM knows what is in the open project, so its answer is about this project.

## Flow

```
Client {question, llm, projectName} -> /llm/chat (Hera server)
Hera server: reads the project, builds the summary
Hera server {query, llm, project} -> RAG POST /chat
RAG: search uses the question only; the prompt gets the pieces, the project, then the question
```

## Steps

1. Client: `/llm/chat` sends the open project's name with the question:
   `{question, llm, projectName}`.
2. Server: read the project's documents with `ProjectApi.documents()`
   (the same data `/projects/documents` serves).
3. Server: build the summary as normal JSON, compact (no spaces, no line breaks).
   - Top: the project name once, and its settings (the `<project>__config__` document).
   - Then one entry per document.
4. Server: keep only these fields per document:
   - the collection (Measurements, Simulations, Cache),
   - `type`,
   - `dataFormat`,
   - a short part of `desc`.
5. Server: drop these fields:
   - `_id`: a database id, no use to the LLM.
   - `projectName`: the same on every document; it is said once at the top.
   - `resource`: file paths or the data itself, can be huge.
6. RAG: `POST /chat` gets a new optional field `project` (text).
   It goes in the prompt between the found pieces and the question.
   The search still uses only the question.
   Only add to the RAG; do not change `GET /stream` or `/search`.

Done when: "This is a risk project, what should I do now?" gets an answer about this project.

Example summary (shown with line breaks here; sent compact):

```json
{"project":"RISK_DEMO",
 "settings":{"defaultCRS":2039},
 "documents":[
  {"collection":"Measurements","type":"ToolkitDataSource","dataFormat":"parquet","desc":{"datasourceName":"YAVNEEL"}},
  {"collection":"Cache","type":"MyResult","dataFormat":"JSON_dict","desc":{"param":1}}]}
```

## Why compact JSON

We measured a sample project with 30 documents (GPT-4's tokenizer, close to llama3's):

- CSV: 455 tokens. Shortest, but every row must have the same columns.
- JSON with field names in a top row and each row an array: 483 tokens.
- Normal JSON, compact: 710 tokens.
- YAML: 800 tokens. Fewer characters than JSON, but the spaces and dashes cost tokens.
- Normal JSON, indented: 1,206 tokens.

Normal compact JSON was picked: it is standard, and we do not invent a format.
What makes the summary small is which fields we keep, not the format.

## How to see the prompt

This prints the exact prompt the RAG sends to the LLM (today, without the project):

```
docker compose exec rag python -c "from hera.utils.rag.search import retrieve, _build_prompt; q = 'How do I add a datasource to a toolkit?'; print(_build_prompt(q, retrieve(q)))"
```

Use it to check how big the prompt is once the project is in it.

## Not decided yet

### How to cut `desc`

`desc` can be very big (workflows hold the whole graph).
Options: keep a few known keys per type, or cut it to a fixed length.

### Many documents of the same type

A project can have hundreds of cache documents.
Option: list each type once with a count, instead of one entry per document.

### The prompt size limit

- llama3 takes about 8,000 tokens in total: the prompt and the answer together.
- The RAG sends no `num_ctx` (Ollama's size setting) today.
  So Ollama uses its own default, 2,048 or 4,096 tokens, depending on its version.
- When the prompt is longer, Ollama cuts the start of it without a warning.
  The start is where the instructions are.
- The instructions plus 5 doc pieces may already be near that limit, before the project is added.
- Fix: the RAG sends `"options": {"num_ctx": ...}` to Ollama. The value comes from a setting.
  This changes `_ollama_generate` in `hera/utils/rag/search.py`.

### A bigger model

- `llama3` (8B): about 4.7 GB, takes 8,000 tokens.
- `llama3.1:8b`: about 4.9 GB, takes up to 128,000 tokens. Same speed class.
- Memory: about 5-6 GB for the model, plus about 1 GB per 8,000 tokens of `num_ctx`.
  So llama3.1 with 32,000 tokens needs about 9 GB.
- llama3 was never chosen on purpose. It is the default in `hera/utils/rag/config.py`
  since the first RAG commit.
- To switch: the compose file passes `RAG_OLLAMA_MODEL` only to the `rag` service.
  The Hera server (`ui/server/llm_download.py`) would still download llama3.
  Pass the same variable to the server too.

### Let the model ask (tool calling)

- There is no context outside the prompt. Everything the LLM uses counts toward the limit:
  the instructions, the doc pieces, the project, earlier messages. A system message counts too.
- Another way: give the LLM a tool to ask for project details, only when it needs them.
  Then the project is not sent up front.
- This needs a model that supports tools. llama3.1 does; llama3 does not.

### How small is small enough

How many tokens may the project summary take? It depends on `num_ctx` and the model above.

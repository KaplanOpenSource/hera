import { Send, StopCircle } from '@mui/icons-material';
import { Alert, Box, Button, FormControlLabel, IconButton, LinearProgress, Paper, Stack, Switch, TextField, Typography } from '@mui/material';
import { KeyboardEvent, useEffect, useRef, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmChatKind, LlmChatMessage, LlmChatPair, RagChunk } from '../../api/ServerApi';
import { useChatStore } from '../../stores/useChatStore';
import { NO_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { ChatPiecesTable } from './ChatPiecesTable';
import { ChatTokens, OllamaTokenCounts } from './ChatTokens';

export const SEARCH_FAILED_TEXT = 'The search failed. Check the server and the RAG in Settings.';
export const NO_PIECES_TEXT = 'No matching doc pieces were found.';
export const CUT_TEXT = 'The answer stopped early. Check the server and the RAG in Settings.';
export const STOPPED_TEXT = 'Stopped.';
export const RAG_ERROR_TEXT = 'The RAG sent an error.';
export const SEND_PROJECT_TEXT = 'Send project details';
export const NEW_CHAT_TEXT = 'New chat';
export const OLDER_NOT_SENT_TEXT = 'Older messages not sent. They do not fit the model.';

// The question line above each answer.
const QUESTION_SX = { fontWeight: 'bold', whiteSpace: 'pre-wrap', mt: 1 };
const ANSWER_SX = { whiteSpace: 'pre-wrap', mt: 1 };

// The chat tab: the earlier pairs, then the last question with its doc pieces and answer growing word by word.
export const ChatPanel = () => {
  const currProjectName = useProjectStore((state) => state.currProjectName);
  const pairs = useChatStore((state) => state.pairs);
  const startChat = useChatStore((state) => state.startChat);
  const addQuestion = useChatStore((state) => state.addQuestion);
  const addAnswerText = useChatStore((state) => state.addAnswerText);
  const [question, setQuestion] = useState('');
  // On: the open project's details go in the prompt.
  const [sendProject, setSendProject] = useState(true);
  // Null until the pieces message came.
  const [chunks, setChunks] = useState<RagChunk[] | null>(null);
  // The RAG's prompt size guess; null until it came.
  const [promptEstimate, setPromptEstimate] = useState<number | null>(null);
  // The RAG's guess for the doc pieces part; null until it came.
  const [piecesEstimate, setPiecesEstimate] = useState<number | null>(null);
  // The RAG's guess for the project part; null without a project.
  const [projectEstimate, setProjectEstimate] = useState<number | null>(null);
  // The RAG's guess for the earlier chat part; null when no pair went in the prompt.
  const [historyEstimate, setHistoryEstimate] = useState<number | null>(null);
  // How many earlier pairs were sent, and how many the RAG put in the prompt (null until it said).
  const [sentPairs, setSentPairs] = useState(0);
  const [promptPairs, setPromptPairs] = useState<number | null>(null);
  // About one token per word message, so this live count is close, not exact.
  const [liveTokenCount, setLiveTokenCount] = useState(0);
  // Null until Ollama's usage message came.
  const [ollamaCounts, setOllamaCounts] = useState<OllamaTokenCounts | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [failed, setFailed] = useState(false);
  const [cut, setCut] = useState(false);
  const [stopped, setStopped] = useState(false);
  const [busy, setBusy] = useState(false);
  // Counts the questions, so each new answer gets a fresh, folded pieces table.
  const [answerCount, setAnswerCount] = useState(0);
  const abortRef = useRef<AbortController | null>(null);

  // Opening another project starts a new chat.
  useEffect(() => {
    if (useChatStore.getState().projectName !== currProjectName) {
      abortRef.current?.abort();
      startChat(currProjectName);
    }
  }, [currProjectName, startChat]);

  const ask = async () => {
    const asked = question.trim();
    if (!asked || busy) {
      return;
    }
    // Pairs with no answer text (an error, or stopped at once) do not help the LLM.
    const history: LlmChatPair[] = [];
    for (const pair of useChatStore.getState().pairs) {
      if (pair.answer) {
        history.push({ question: pair.question, answer: pair.answer });
      }
    }
    const controller = new AbortController();
    abortRef.current = controller;
    addQuestion(asked);
    setQuestion('');
    setBusy(true);
    setChunks(null);
    setPromptEstimate(null);
    setPiecesEstimate(null);
    setProjectEstimate(null);
    setHistoryEstimate(null);
    setSentPairs(history.length);
    setPromptPairs(null);
    setLiveTokenCount(0);
    setOllamaCounts(null);
    setError(null);
    setFailed(false);
    setCut(false);
    setStopped(false);
    setAnswerCount((count) => count + 1);
    let ended = false;
    const onMessage = (message: LlmChatMessage) => {
      if (message.kind === LlmChatKind.Pieces) {
        setChunks(message.chunks ?? []);
      } else if (message.kind === LlmChatKind.PromptEstimate) {
        setPromptEstimate(message.prompt_tokens ?? null);
        setPiecesEstimate(message.pieces_tokens ?? null);
        setProjectEstimate(message.project_tokens ?? null);
        setHistoryEstimate(message.history_tokens ?? null);
        setPromptPairs(message.history_pairs ?? null);
      } else if (message.kind === LlmChatKind.Token) {
        addAnswerText(message.text ?? '');
        setLiveTokenCount((count) => count + 1);
      } else if (message.kind === LlmChatKind.Usage) {
        setOllamaCounts({ promptTokens: message.prompt_tokens ?? null, answerTokens: message.answer_tokens ?? 0 });
      } else if (message.kind === LlmChatKind.Done) {
        ended = true;
      } else if (message.kind === LlmChatKind.Error) {
        ended = true;
        setError(message.error || RAG_ERROR_TEXT);
      }
    };
    let projectName: string | undefined = undefined;
    if (sendProject && currProjectName && currProjectName !== NO_PROJECT) {
      projectName = currProjectName;
    }
    const ok = await serverApi.llmChat(asked, true, onMessage, controller.signal, projectName, history);
    abortRef.current = null;
    setBusy(false);
    setFailed(!ok);
    setCut(ok && !ended && !controller.signal.aborted);
  };

  const stop = () => {
    abortRef.current?.abort();
    setStopped(true);
  };

  const newChat = () => {
    startChat(currProjectName);
  };

  // Enter asks; Shift+Enter starts a new line.
  const onKeyDown = (event: KeyboardEvent) => {
    if (event.key === 'Enter' && !event.shiftKey) {
      event.preventDefault();
      ask();
    }
  };

  const earlierPairs = pairs.slice(0, -1);
  let lastPair: LlmChatPair | null = null;
  if (pairs.length > 0) {
    lastPair = pairs[pairs.length - 1];
  }
  const olderNotSent = promptPairs !== null && promptPairs < sentPairs;
  return (
    <Paper sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      <Box sx={{ flex: 1, minHeight: 0, overflow: 'auto', p: 1 }}>
        {earlierPairs.map((pair, index) => (
          <Box key={index}>
            <Typography variant="body2" sx={QUESTION_SX}>{pair.question}</Typography>
            {pair.answer && <Typography variant="body2" sx={ANSWER_SX}>{pair.answer}</Typography>}
          </Box>
        ))}
        {lastPair && (
          <Box>
            <Typography variant="body2" sx={QUESTION_SX}>{lastPair.question}</Typography>
            {failed && <Alert severity="error">{SEARCH_FAILED_TEXT}</Alert>}
            {error && <Alert severity="warning">{error}</Alert>}
            {olderNotSent && <Typography variant="caption" color="text.secondary">{OLDER_NOT_SENT_TEXT}</Typography>}
            {chunks && chunks.length === 0 && <Typography variant="body2">{NO_PIECES_TEXT}</Typography>}
            {chunks && chunks.length > 0 && <ChatPiecesTable key={answerCount} chunks={chunks} />}
            {lastPair.answer && <Typography variant="body2" sx={ANSWER_SX}>{lastPair.answer}</Typography>}
            {(promptEstimate !== null || liveTokenCount > 0 || ollamaCounts) && (
              <ChatTokens
                promptEstimate={promptEstimate}
                piecesEstimate={piecesEstimate}
                projectEstimate={projectEstimate}
                historyEstimate={historyEstimate}
                liveCount={liveTokenCount}
                ollamaCounts={ollamaCounts}
              />
            )}
            {cut && <Alert severity="warning">{CUT_TEXT}</Alert>}
            {stopped && <Typography variant="body2" color="text.secondary">{STOPPED_TEXT}</Typography>}
            {busy && <LinearProgress sx={{ mt: 1 }} />}
          </Box>
        )}
      </Box>
      <Stack direction="row" alignItems="center" justifyContent="space-between" sx={{ px: 1 }}>
        <FormControlLabel
          control={<Switch size="small" checked={sendProject} onChange={(event) => setSendProject(event.target.checked)} />}
          label={<Typography variant="body2">{SEND_PROJECT_TEXT}</Typography>}
        />
        <Button size="small" onClick={newChat} disabled={busy || pairs.length === 0}>{NEW_CHAT_TEXT}</Button>
      </Stack>
      <Stack direction="row" spacing={1} alignItems="flex-end" sx={{ p: 1, pt: 0 }}>
        <TextField
          fullWidth
          multiline
          maxRows={6}
          size="small"
          placeholder="Ask about Hera"
          value={question}
          onChange={(event) => setQuestion(event.target.value)}
          onKeyDown={onKeyDown}
          disabled={busy}
        />
        {busy && (
          <IconButton aria-label="Stop" onClick={stop}>
            <StopCircle />
          </IconButton>
        )}
        {!busy && (
          <IconButton aria-label="Ask" onClick={ask} disabled={!question.trim()}>
            <Send />
          </IconButton>
        )}
      </Stack>
    </Paper>
  );
};

import { Box, Paper } from '@mui/material';
import { useEffect, useRef, useState } from 'react';
import { serverApi } from '../../api/api';
import { LlmChatKind, LlmChatMessage, LlmChatPair, RagChunk } from '../../api/ServerApi';
import { ChatTurn, useChatStore } from '../../stores/useChatStore';
import { NO_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { ChatLastPair } from './ChatLastPair';
import { ChatPairView } from './ChatPairView';
import { ChatPromptBox } from './ChatPromptBox';
import { RAG_ERROR_TEXT } from './chatTexts';

const NO_PAIRS: ChatTurn[] = [];

// One chat tab: the earlier pairs, then the last question with its doc pieces and answer growing word by word.
export const ChatPanel = ({
  chatId,
  onNewChat,
}: {
  chatId: string,
  onNewChat: () => void,
}) => {
  const currProjectName = useProjectStore((state) => state.currProjectName);
  const pairs = useChatStore((state) => state.chats[chatId] ?? NO_PAIRS);
  const addQuestion = useChatStore((state) => state.addQuestion);
  const addAnswerText = useChatStore((state) => state.addAnswerText);
  const setLastTokens = useChatStore((state) => state.setLastTokens);
  // Null until the pieces message came.
  const [chunks, setChunks] = useState<RagChunk[] | null>(null);
  // How many earlier pairs were sent, and how many the RAG put in the prompt (null until it said).
  const [sentPairs, setSentPairs] = useState(0);
  const [promptPairs, setPromptPairs] = useState<number | null>(null);
  const [answerState, setAnswerState] = useState(ChatAnswerStateEnum.Idle);
  // The error message text; used only with the Error state.
  const [error, setError] = useState<string | null>(null);
  // Counts the questions, so each new answer gets a fresh, folded pieces table.
  const [answerCount, setAnswerCount] = useState(0);
  const abortRef = useRef<AbortController | null>(null);

  // Closing the tab stops its answer.
  useEffect(() => {
    return () => {
      abortRef.current?.abort();
    };
  }, []);

  const busy = answerState === ChatAnswerStateEnum.Running;

  const ask = async (question: string, sendProject: boolean) => {
    const asked = question.trim();
    if (!asked || busy) {
      return;
    }
    // Pairs with no answer text (an error, or stopped at once) do not help the LLM.
    const history: LlmChatPair[] = [];
    for (const pair of useChatStore.getState().chats[chatId] ?? NO_PAIRS) {
      if (pair.answer) {
        history.push({ question: pair.question, answer: pair.answer });
      }
    }
    const controller = new AbortController();
    abortRef.current = controller;
    addQuestion(chatId, asked);
    setAnswerState(ChatAnswerStateEnum.Running);
    setChunks(null);
    setSentPairs(history.length);
    setPromptPairs(null);
    setError(null);
    setAnswerCount((count) => count + 1);
    let ended = false;
    let gotError = false;
    const onMessage = (message: LlmChatMessage) => {
      // A newer question owns the last pair now; this older stream must not write into it.
      if (abortRef.current !== controller) {
        return;
      }
      if (message.kind === LlmChatKind.Pieces) {
        setChunks(message.chunks ?? []);
      } else if (message.kind === LlmChatKind.PromptEstimate) {
        setLastTokens(chatId, {
          promptEstimate: message.prompt_tokens ?? null,
          piecesEstimate: message.pieces_tokens ?? null,
          projectEstimate: message.project_tokens ?? null,
          historyEstimate: message.history_tokens ?? null,
        });
        setPromptPairs(message.history_pairs ?? null);
      } else if (message.kind === LlmChatKind.Token) {
        addAnswerText(chatId, message.text ?? '');
      } else if (message.kind === LlmChatKind.Usage) {
        setLastTokens(chatId, { ollamaCounts: { promptTokens: message.prompt_tokens ?? null, answerTokens: message.answer_tokens ?? 0 } });
      } else if (message.kind === LlmChatKind.Done) {
        ended = true;
      } else if (message.kind === LlmChatKind.Error) {
        ended = true;
        gotError = true;
        setError(message.error || RAG_ERROR_TEXT);
      }
    };
    let projectName: string | undefined = undefined;
    if (sendProject && currProjectName && currProjectName !== NO_PROJECT) {
      projectName = currProjectName;
    }
    const ok = await serverApi.llmChat(asked, true, onMessage, controller.signal, projectName, history);
    // The end of an older answer, after Stop and a new question, changes nothing.
    if (abortRef.current !== controller) {
      return;
    }
    abortRef.current = null;
    // Stop already set Stopped; closing the tab needs nothing.
    if (controller.signal.aborted) {
      return;
    }
    if (gotError) {
      setAnswerState(ChatAnswerStateEnum.Error);
    } else if (!ok) {
      setAnswerState(ChatAnswerStateEnum.Failed);
    } else if (!ended) {
      setAnswerState(ChatAnswerStateEnum.Cut);
    } else {
      setAnswerState(ChatAnswerStateEnum.Done);
    }
  };

  const stop = () => {
    abortRef.current?.abort();
    setAnswerState(ChatAnswerStateEnum.Stopped);
  };

  const earlierPairs = pairs.slice(0, -1);
  let lastPair: ChatTurn | null = null;
  if (pairs.length > 0) {
    lastPair = pairs[pairs.length - 1];
  }
  const olderNotSent = promptPairs !== null && promptPairs < sentPairs;
  return (
    <Paper sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      <Box sx={{ flex: 1, minHeight: 0, overflow: 'auto', p: 1 }}>
        {earlierPairs.map((pair, index) => (
          <ChatPairView key={index} pair={pair} />
        ))}
        {lastPair && (
          <ChatLastPair
            pair={lastPair}
            chunks={chunks}
            answerCount={answerCount}
            answerState={answerState}
            error={error}
            olderNotSent={olderNotSent}
          />
        )}
      </Box>
      <ChatPromptBox
        answerState={answerState}
        hasPairs={pairs.length > 0}
        onAsk={ask}
        onStop={stop}
        onNewChat={onNewChat}
      />
    </Paper>
  );
};

import { Box, Paper } from '@mui/material';
import { useEffect, useRef } from 'react';
import { serverApi } from '../../api/api';
import { LlmChatMessage } from '../../api/ServerApi';
import { ChatObj } from '../../objects/ChatObj';
import { ChatTurn } from '../../objects/ChatTurn';
import { useChatStore } from '../../stores/useChatStore';
import { NO_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { ChatPromptBox } from './ChatPromptBox';
import { ChatTurnView } from './ChatTurnView';

const NO_TURNS: ChatTurn[] = [];

// One chat tab: every turn, the last one with its answer growing word by word.
export const ChatPanel = ({
  chatId,
  onNewChat,
}: {
  chatId: string,
  onNewChat: () => void,
}) => {
  const currProjectName = useProjectStore((state) => state.currProjectName);
  const turns = useChatStore((state) => state.chats[chatId] ?? NO_TURNS);
  const updateChat = useChatStore((state) => state.updateChat);
  const abortRef = useRef<AbortController | null>(null);

  // Closing the tab stops its answer.
  useEffect(() => {
    return () => {
      abortRef.current?.abort();
      useChatStore.getState().updateChat(chatId, (chat) => chat.withStopped());
    };
  }, [chatId]);

  const chat = new ChatObj(turns);

  const ask = async (question: string, sendProject: boolean) => {
    const asked = question.trim();
    if (!asked || chat.busy) {
      return;
    }
    const history = new ChatObj(useChatStore.getState().chats[chatId] ?? NO_TURNS).historyToSend();
    const controller = new AbortController();
    abortRef.current = controller;
    updateChat(chatId, (current) => current.withQuestion(asked, history.length));
    const onMessage = (message: LlmChatMessage) => {
      // A newer question owns the last turn now; this older stream must not write into it.
      if (abortRef.current !== controller) {
        return;
      }
      updateChat(chatId, (current) => current.withMessage(message));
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
    updateChat(chatId, (current) => current.withStreamEnd(ok));
  };

  const stop = () => {
    abortRef.current?.abort();
    updateChat(chatId, (current) => current.withStopped());
  };

  let answerState = ChatAnswerStateEnum.Idle;
  if (chat.lastTurn) {
    answerState = chat.lastTurn.answerState;
  }
  return (
    <Paper sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      <Box sx={{ flex: 1, minHeight: 0, overflow: 'auto', p: 1 }}>
        {chat.turns.map((turn, index) => (
          <ChatTurnView key={index} turn={turn} />
        ))}
      </Box>
      <ChatPromptBox
        answerState={answerState}
        hasTurns={chat.turns.length > 0}
        onAsk={ask}
        onStop={stop}
        onNewChat={onNewChat}
      />
    </Paper>
  );
};

import { Box, Paper } from '@mui/material';
import { useEffect, useRef } from 'react';
import { serverApi } from '../../api/api';
import { useConfirm } from '../../elements/useConfirm';
import { deleteChat, loadSavedChat } from '../../io/savedChats';
import { LlmChatMessage } from '../../api/ServerApi';
import { ChatObj } from '../../objects/ChatObj';
import { turnsOf, useChatStore } from '../../stores/useChatStore';
import { NO_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { ChatPromptBox } from './ChatPromptBox';
import { ChatTurnView } from './ChatTurnView';

// One chat tab: every turn, the last one with its answer growing word by word.
export const ChatPanel = ({
  chatId,
}: {
  chatId: string,
}) => {
  const currProjectName = useProjectStore((state) => state.currProjectName);
  const turns = useChatStore((state) => turnsOf(state.chats[chatId]));
  const canSave = useChatStore((state) => state.canSave);
  const updateChat = useChatStore((state) => state.updateChat);
  const abortRef = useRef<AbortController | null>(null);
  const { confirmOpen, ConfirmDialog } = useConfirm();

  // A new chat joins the list; a saved chat whose turns are not here loads them.
  useEffect(() => {
    const { projectName, chats, addChat } = useChatStore.getState();
    const item = chats[chatId];
    if (!item) {
      addChat(chatId);
      return;
    }
    if (!item.turns) {
      loadSavedChat(projectName, chatId);
    }
  }, [chatId]);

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
    const history = new ChatObj(turnsOf(useChatStore.getState().chats[chatId])).historyToSend();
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

  // Asks first, then deletes the file and takes the chat off the list; the layout closes its tab.
  const removeChat = async () => {
    const { confirmed } = await confirmOpen({ title: 'Delete this chat?', message: 'Its saved file is removed.' });
    if (!confirmed) {
      return;
    }
    await deleteChat(chatId);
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
        canSave={canSave}
        onAsk={ask}
        onStop={stop}
        onDelete={removeChat}
      />
      {ConfirmDialog}
    </Paper>
  );
};

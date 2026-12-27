import { serverApi } from '../api/api';
import { ChatObj } from '../objects/ChatObj';
import { ChatTurn } from '../objects/ChatTurn';
import { ChatItemsById, useChatStore } from '../stores/useChatStore';

// Asks the server for the project's saved chats and whether it can save.
export const refreshSavedChats = async (projectName: string) => {
  const answer = await serverApi.llmChats(projectName);
  if (!answer) {
    return;
  }
  useChatStore.getState().setChatList(projectName, answer.canSave, answer.chats);
};

// Writes the whole chat to the project's chat folder; skipped when the project cannot save.
const saveChat = async (projectName: string, chatId: string, turns: ChatTurn[]) => {
  if (useChatStore.getState().canSave !== true) {
    return;
  }
  const saved = await serverApi.llmChatSave(projectName, chatId, turns);
  if (!saved) {
    return;
  }
  useChatStore.getState().markSaved(projectName, chatId, turns);
};

// A store listener: saves each chat whose answer just ended, in any end state; never one still Running.
export const saveEndedChats = (state: { projectName: string, chats: ChatItemsById }, prev: { chats: ChatItemsById }) => {
  for (const [chatId, item] of Object.entries(state.chats)) {
    const before = prev.chats[chatId];
    if (!before || !before.turns || !item.turns || item.turns === before.turns) {
      continue;
    }
    if (new ChatObj(before.turns).busy && !new ChatObj(item.turns).busy) {
      saveChat(state.projectName, chatId, item.turns);
    }
  }
};

// Stops every running answer; the listener above then saves each one.
export const stopRunningChats = () => {
  const { chats, updateChat } = useChatStore.getState();
  for (const chatId of Object.keys(chats)) {
    updateChat(chatId, (chat) => chat.withStopped());
  }
};

// A closed chat tab: a running answer stops now, so the listener above saves it before its turns drop.
export const stopAndDropChat = (chatId: string) => {
  useChatStore.getState().updateChat(chatId, (chat) => chat.withStopped());
  queueMicrotask(() => {
    useChatStore.getState().dropTurns(chatId);
  });
};

// Loads the turns of a saved chat into the store.
export const loadSavedChat = async (projectName: string, chatId: string) => {
  const answer = await serverApi.llmChatLoad(projectName, chatId);
  if (!answer) {
    return;
  }
  useChatStore.getState().setTurns(projectName, chatId, answer.turns);
};

// Removes the chat's file when it has one, then takes it off the list; true when it worked.
export const deleteChat = async (chatId: string): Promise<boolean> => {
  const { projectName, chats } = useChatStore.getState();
  const item = chats[chatId];
  if (item && item.saved) {
    const answer = await serverApi.llmChatDelete(projectName, chatId);
    if (!answer) {
      return false;
    }
  }
  useChatStore.getState().removeChat(chatId);
  return true;
};

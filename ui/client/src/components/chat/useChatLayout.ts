import { useEffect, useMemo } from 'react';
import { refreshSavedChats, saveEndedChats, stopRunningChats } from '../../io/savedChats';
import { useChatStore } from '../../stores/useChatStore';
import { LayoutModel } from '../layout/LayoutModel';
import { ChatLayout } from './ChatLayout';

// Starts the chat work for a layout and its project; returns the layout's chat tabs.
export const useChatLayout = (layout: LayoutModel, projectName: string): ChatLayout => {
  const chatLayout = useMemo(() => {
    return new ChatLayout(layout);
  }, [layout]);

  // Each answer that ends is saved, in any end state.
  useEffect(() => {
    return useChatStore.subscribe(saveEndedChats);
  }, []);

  // Opening another project stops and saves running answers, closes all chat tabs, empties the store, and lists its saved chats.
  useEffect(() => {
    stopRunningChats();
    chatLayout.closeChatTabs();
    useChatStore.getState().clearChats(projectName);
    refreshSavedChats(projectName);
  }, [projectName]);

  // Tabs follow the chat list, read from the store without a re-render per word.
  useEffect(() => {
    return useChatStore.subscribe((state) => {
      chatLayout.closeMissingChats(state.chats);
      chatLayout.syncChatTabNames(state.chats);
    });
  }, [chatLayout]);

  return chatLayout;
};

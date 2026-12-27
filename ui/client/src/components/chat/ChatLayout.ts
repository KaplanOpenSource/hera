import { TabNode } from 'flexlayout-react';
import { ChatItemsById, useChatStore } from '../../stores/useChatStore';
import { LayoutModel } from '../layout/LayoutModel';
import { CHAT_TAB_NAME, chatTab } from '../layout/tabs/ChatTab';
import { makeChatId } from './makeChatId';

// The chat tabs of one layout: where they open, the last one used, their names, and closing them.
export class ChatLayout {
  constructor(private readonly layout: LayoutModel) {}

  // The last chat tab used if it is still open, else the last open chat tab.
  private lastChatTab(): TabNode | undefined {
    const lastChatTabId = useChatStore.getState().lastChatTabId;
    if (lastChatTabId) {
      const tab = this.layout.getTab(lastChatTabId);
      if (tab) {
        return tab;
      }
    }
    const tabs = this.layout.tabsOfKind(chatTab);
    return tabs[tabs.length - 1];
  }

  // Select a chat's tab, or open it next to the last chat used, or in the details panel.
  private openTab(chatId: string, question: string): void {
    this.layout.openOrSelectTab(chatTab.node(chatId, question), this.lastChatTab()?.getId());
    useChatStore.getState().setLastChatTabId(chatId);
  }

  openNewChatTab(): void {
    // In the list first, so its tab is not closed as missing.
    const chatId = makeChatId();
    useChatStore.getState().addChat(chatId);
    this.openTab(chatId, '');
  }

  // The header button: select the last chat tab used, or open a new chat.
  openOrFocusChatTab(): void {
    const tab = this.lastChatTab();
    if (!tab) {
      this.openNewChatTab();
      return;
    }
    this.layout.selectTab(tab.getId());
    useChatStore.getState().setLastChatTabId(tab.getId());
  }

  // A picked chat: select its tab, or open it in its own tab named after its first question.
  openOrSelectChatTab(chatId: string): void {
    let question = '';
    const item = useChatStore.getState().chats[chatId];
    if (item) {
      question = item.title;
    }
    this.openTab(chatId, question);
  }

  closeChatTabs(): void {
    for (const t of this.layout.tabsOfKind(chatTab)) {
      this.layout.closeTab(t.getId());
    }
  }

  // Name each chat tab still called "Chat" after its first question.
  syncChatTabNames(chats: ChatItemsById): void {
    for (const t of this.layout.tabsOfKind(chatTab)) {
      const item = chats[t.getId()];
      if (item && item.title.trim() && t.getName() === CHAT_TAB_NAME) {
        this.layout.renameTab(t.getId(), chatTab.tabName(item.title));
      }
    }
  }

  // Close chat tabs whose chat is no longer in the list (e.g. after it was deleted).
  closeMissingChats(chats: ChatItemsById): void {
    for (const t of this.layout.tabsOfKind(chatTab)) {
      if (!chats[t.getId()]) {
        this.layout.closeTab(t.getId());
      }
    }
  }
}

import { describe, it, expect, vi, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup } from '@testing-library/react';
import { Model, TabNode } from 'flexlayout-react';
import { ChatLayout } from '../src/components/chat/ChatLayout';
import { LayoutModel } from '../src/components/layout/LayoutModel';
import { CHAT_TAB_NAME, chatTab } from '../src/components/layout/tabs/ChatTab';
import { DashboardHeader } from '../src/components/header/DashboardHeader';
import { ChatItem, useChatStore } from '../src/stores/useChatStore';

vi.mock('../src/components/header/PageTitle', () => ({
  PageTitle: () => null,
}));
vi.mock('../src/components/header/ProjectChooser', () => ({
  ProjectChooser: () => null,
}));
vi.mock('../src/components/header/ProjectMenuButton', () => ({
  ProjectMenuButton: () => null,
}));
vi.mock('../src/components/header/ManageProjectsButton', () => ({
  ManageProjectsButton: () => null,
}));
vi.mock('../src/components/project/ProjectViewSettingsButton', () => ({
  ProjectViewSettingsButton: () => null,
}));

const chatTabs = (model: Model): TabNode[] => {
  const tabs: TabNode[] = [];
  model.visitNodes((node) => {
    if (node.getType() === 'tab' && (node as TabNode).getComponent() === 'chat') {
      tabs.push(node as TabNode);
    }
  });
  return tabs;
};

const selectedChatIds = (model: Model): string[] => {
  const ids: string[] = [];
  for (const tab of chatTabs(model)) {
    if (tab.isSelected()) {
      ids.push(tab.getId());
    }
  }
  return ids;
};

const itemOf = (title: string): ChatItem => {
  return { title, questionCount: 1, turns: [], saved: false };
};

// Open a chat the way the app does: add it to the list, then open its tab.
const openChat = (chats: ChatLayout, chatId: string): string => {
  useChatStore.getState().addChat(chatId);
  chats.openOrSelectChatTab(chatId);
  return chatId;
};

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {}, lastChatTabId: undefined });
});

describe('ChatLayout chat tabs', () => {
  it('opens a new chat tab in the details tabset, with the chat id as tab id', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    chats.openOrFocusChatTab();

    const tabs = chatTabs(layout.model);
    expect(tabs).toHaveLength(1);
    const chatId = tabs[0].getId();
    expect(chatId).toMatch(/^chat-/);
    expect(Object.keys(useChatStore.getState().chats)).toEqual([chatId]);
    expect(tabs[0].getConfig()).toEqual({ chatId });
    expect(tabs[0].getName()).toBe(CHAT_TAB_NAME);
    expect(tabs[0].getParent()!.getId()).toBe('details-tabset');
  });

  it('keeps many chat tabs open, each with its own id', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const first = openChat(chats, 'chat-a');
    const second = openChat(chats, 'chat-b');

    expect(chatTabs(layout.model).map((tab) => tab.getId())).toEqual([first, second]);
    expect(first).not.toBe(second);
  });

  it('the header button selects the last chat tab used, and opens no new one', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const first = openChat(chats, 'chat-a');
    openChat(chats, 'chat-b');
    chatTab.onSelected(first);
    layout.openOrFocusDetailsTab('config', { allDocuments: [] } as any);
    expect(selectedChatIds(layout.model)).toEqual([]);

    chats.openOrFocusChatTab();

    expect(chatTabs(layout.model)).toHaveLength(2);
    expect(selectedChatIds(layout.model)).toEqual([first]);
  });

  it('the header button selects another chat tab when the last one used was closed', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const first = openChat(chats, 'chat-a');
    const second = openChat(chats, 'chat-b');
    layout.model.doAction({ type: 'FlexLayout_DeleteTab', data: { node: second } } as any);
    layout.openOrFocusDetailsTab('config', { allDocuments: [] } as any);

    chats.openOrFocusChatTab();

    expect(chatTabs(layout.model).map((tab) => tab.getId())).toEqual([first]);
    expect(selectedChatIds(layout.model)).toEqual([first]);
  });

  it('closes all chat tabs', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    openChat(chats, 'chat-a');
    openChat(chats, 'chat-b');

    chats.closeChatTabs();

    expect(chatTabs(layout.model)).toHaveLength(0);
  });

  it('names a chat tab after its first question, only once', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const chatId = openChat(chats, 'chat-a');
    chats.syncChatTabNames({ [chatId]: itemOf('') });
    expect(chatTabs(layout.model)[0].getName()).toBe(CHAT_TAB_NAME);

    chats.syncChatTabNames({ [chatId]: itemOf('what is an agent?') });
    chats.syncChatTabNames({ [chatId]: itemOf('and then?') });

    expect(chatTabs(layout.model)[0].getName()).toBe('what is an agent?');
  });

  it('opens a saved chat in a tab named after its title, then selects it on the next open', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const other = openChat(chats, 'chat-a');
    useChatStore.setState({ chats: { ...useChatStore.getState().chats, 'chat-x': itemOf('what is an agent?') } });
    chats.openOrSelectChatTab('chat-x');
    chatTab.onSelected(other);
    layout.model.doAction({ type: 'FlexLayout_SelectTab', data: { tabNode: other } } as any);

    chats.openOrSelectChatTab('chat-x');

    expect(chatTabs(layout.model).map((tab) => tab.getName())).toEqual([CHAT_TAB_NAME, 'what is an agent?']);
    expect(selectedChatIds(layout.model)).toEqual(['chat-x']);
  });

  it('closes the chat tabs whose chat is not in the list', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const first = openChat(chats, 'chat-a');
    const second = openChat(chats, 'chat-b');
    const item: ChatItem = { title: '', questionCount: 0, turns: [], saved: false };

    chats.closeMissingChats({ [second]: item });

    expect(chatTabs(layout.model).map((tab) => tab.getId())).toEqual([second]);
    expect(layout.model.getNodeById(first)).toBeUndefined();
  });

  it('keeps the chat tabs on a layout reset', () => {
    const layout = LayoutModel.create(true);
    const chats = new ChatLayout(layout);
    const chatId = openChat(chats, 'chat-a');

    const reset = layout.resetKeepingDetails(true, undefined);

    expect(chatTabs(reset.model).map((tab) => tab.getId())).toEqual([chatId]);
  });
});

describe('ChatTab name', () => {
  it('cuts a long question short, on one line', () => {
    expect(chatTab.tabName('short')).toBe('short');
    expect(chatTab.tabName('how do I run\na  long   workflow with many steps?')).toBe('how do I run a long workflow w...');
  });
});

describe('DashboardHeader chat button', () => {
  it('calls onOpenChat when clicked', () => {
    const onOpenChat = vi.fn();
    render(<DashboardHeader onResetLayout={() => {}} onOpenChat={onOpenChat} />);

    fireEvent.click(screen.getByTestId('ChatIcon').closest('button')!);

    expect(onOpenChat).toHaveBeenCalledTimes(1);
  });
});

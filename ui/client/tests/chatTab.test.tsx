import { describe, it, expect, vi, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup } from '@testing-library/react';
import { Model, TabNode } from 'flexlayout-react';
import { LayoutModel } from '../src/components/layout/LayoutModel';
import { CHAT_TAB_NAME, chatTab } from '../src/components/layout/tabs/ChatTab';
import { DashboardHeader } from '../src/components/header/DashboardHeader';
import { LlmChatKind } from '../src/api/ServerApi';
import { ChatTurn } from '../src/objects/ChatTurn';
import { useChatStore } from '../src/stores/useChatStore';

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
    if (node.getType() === 'tab' && node.getComponent() === 'chat') {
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

const turnOf = (question: string): ChatTurn => {
  return { question, answer: '' } as ChatTurn;
};

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
});

describe('LayoutModel chat tabs', () => {
  it('opens a new chat tab in the details tabset, with the chat id as tab id', () => {
    const layout = LayoutModel.create(true);
    const chatId = layout.openNewChatTab();

    const tabs = chatTabs(layout.model);
    expect(tabs).toHaveLength(1);
    expect(tabs[0].getId()).toBe(chatId);
    expect(chatId).toMatch(/^chat-/);
    expect(tabs[0].getConfig()).toEqual({ chatId });
    expect(tabs[0].getName()).toBe(CHAT_TAB_NAME);
    expect(tabs[0].getParent()!.getId()).toBe('details-tabset');
  });

  it('keeps many chat tabs open, each with its own id', () => {
    const layout = LayoutModel.create(true);
    const first = layout.openNewChatTab();
    const second = layout.openNewChatTab();

    expect(chatTabs(layout.model).map((tab) => tab.getId())).toEqual([first, second]);
    expect(first).not.toBe(second);
  });

  it('the header button opens a chat tab when none is open', () => {
    const layout = LayoutModel.create(true);
    layout.openOrFocusChatTab();

    expect(chatTabs(layout.model)).toHaveLength(1);
  });

  it('the header button selects the last chat tab used, and opens no new one', () => {
    const layout = LayoutModel.create(true);
    const first = layout.openNewChatTab();
    layout.openNewChatTab();
    layout.noteTabSelected(first);
    layout.openOrFocusDetailsTab('config', { allDocuments: [] } as any);
    expect(selectedChatIds(layout.model)).toEqual([]);

    layout.openOrFocusChatTab();

    expect(chatTabs(layout.model)).toHaveLength(2);
    expect(selectedChatIds(layout.model)).toEqual([first]);
  });

  it('the header button selects another chat tab when the last one used was closed', () => {
    const layout = LayoutModel.create(true);
    const first = layout.openNewChatTab();
    const second = layout.openNewChatTab();
    layout.model.doAction({ type: 'FlexLayout_DeleteTab', data: { node: second } } as any);
    layout.openOrFocusDetailsTab('config', { allDocuments: [] } as any);

    layout.openOrFocusChatTab();

    expect(chatTabs(layout.model).map((tab) => tab.getId())).toEqual([first]);
    expect(selectedChatIds(layout.model)).toEqual([first]);
  });

  it('closes all chat tabs', () => {
    const layout = LayoutModel.create(true);
    layout.openNewChatTab();
    layout.openNewChatTab();

    layout.closeChatTabs();

    expect(chatTabs(layout.model)).toHaveLength(0);
  });

  it('names a chat tab after its first question, only once', () => {
    const layout = LayoutModel.create(true);
    const chatId = layout.openNewChatTab();
    layout.syncChatTabNames({ [chatId]: [] });
    expect(chatTabs(layout.model)[0].getName()).toBe(CHAT_TAB_NAME);

    layout.syncChatTabNames({ [chatId]: [turnOf('what is an agent?')] });
    layout.syncChatTabNames({ [chatId]: [turnOf('what is an agent?'), turnOf('and then?')] });

    expect(chatTabs(layout.model)[0].getName()).toBe('what is an agent?');
  });

  it('keeps the chat tabs on a layout reset', () => {
    const layout = LayoutModel.create(true);
    const chatId = layout.openNewChatTab();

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

describe('useChatStore chats', () => {
  it('keeps each chat apart, drops one, and clears all', () => {
    const store = useChatStore.getState();
    store.updateChat('chat-a', (chat) => chat.withQuestion('one', 0));
    store.updateChat('chat-b', (chat) => chat.withQuestion('two', 0));
    store.updateChat('chat-a', (chat) => chat.withMessage({ kind: LlmChatKind.Token, text: 'A gas.' }));

    expect(useChatStore.getState().chats['chat-a']).toMatchObject([{ question: 'one', answer: 'A gas.' }]);
    expect(useChatStore.getState().chats['chat-b']).toMatchObject([{ question: 'two', answer: '' }]);

    store.dropChat('chat-a');
    expect(Object.keys(useChatStore.getState().chats)).toEqual(['chat-b']);

    store.clearChats();
    expect(useChatStore.getState().chats).toEqual({});
  });

  it('ignores answer text for a chat that was dropped', () => {
    useChatStore.getState().updateChat('chat-gone', (chat) => chat.withMessage({ kind: LlmChatKind.Token, text: 'late' }));

    expect(useChatStore.getState().chats).toEqual({});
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

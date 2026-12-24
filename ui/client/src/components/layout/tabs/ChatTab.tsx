import { IJsonTabNode } from 'flexlayout-react';
import { ReactNode } from 'react';
import { ChatPanel } from '../../chat/ChatPanel';
import { CHAT_ID_PREFIX } from '../../chat/makeChatId';
import { stopAndDropChat } from '../../../io/savedChats';
import { useChatStore } from '../../../stores/useChatStore';
import { LayoutTab, TabRenderContext } from './LayoutTab';
import { TabKind } from './TabKind';

// The name of a chat tab before its first question.
export const CHAT_TAB_NAME = 'Chat';
const NAME_LENGTH = 30;

// One LLM chat. The tab id is the chat id, made once when the tab opens.
export class ChatTab extends LayoutTab {
  readonly kind = TabKind.Chat;
  readonly keepOnReset = true;

  get prefix(): string {
    return CHAT_ID_PREFIX;
  }

  // A chat id already starts with the prefix, so it is the tab id as is.
  id(chatId: string): string {
    return chatId;
  }

  // The start of the first question, cut short.
  tabName(question: string): string {
    const oneLine = question.replace(/\s+/g, ' ').trim();
    if (oneLine.length <= NAME_LENGTH) {
      return oneLine;
    }
    return `${oneLine.slice(0, NAME_LENGTH).trimEnd()}...`;
  }

  // A saved chat opens with its first question as the name.
  node(chatId: string, question = ''): IJsonTabNode {
    let name = CHAT_TAB_NAME;
    if (question.trim()) {
      name = this.tabName(question);
    }
    return {
      ...this.baseNode(chatId),
      name,
      config: { chatId },
    };
  }

  onClosed(tabId: string): void {
    stopAndDropChat(tabId);
  }

  // Remember it as the last chat tab used.
  onSelected(tabId: string): void {
    useChatStore.getState().setLastChatTabId(tabId);
  }

  render({ config }: TabRenderContext): ReactNode {
    return <ChatPanel key={config?.chatId} chatId={config?.chatId} />;
  }
}

export const chatTab = new ChatTab();

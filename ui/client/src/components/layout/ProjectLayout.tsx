import { Box, useTheme } from '@mui/material';
import { Action, Actions, ITabRenderValues, Layout, Model, NodeMouseEvent, TabNode } from 'flexlayout-react';
import { useCallback, useEffect, useRef, useState } from 'react';
import { useNavigate } from 'react-router-dom';
import { ProjectObj } from '../../objects/ProjectObj';
import { classifyItemId, idDocId, idFromDocId, ItemKind } from '../../shared/idDocId';
import { classifyTab } from '../../shared/tabKind';
import { TAB_KIND_STYLES } from '../../shared/tabKindConfig';
import { projectPath } from '../../shared/projectPath';
import { useExplorerPanelStore } from '../../stores/useExplorerPanelStore';
import { DEFAULT_PROJECT, useProjectStore } from '../../stores/useProjectStore';
import { useShowDocumentStore } from '../../stores/useShowDocumentStore';
import { useWorkflowRunStore } from '../../stores/useWorkflowRunStore';
import { useFlexlayoutTheme } from '../../theme';
import { useChatLayout } from '../chat/useChatLayout';
import { hasPreview } from '../details/PreviewPanel';
import { ProjectHelp } from '../help/ProjectHelp';
import { WelcomeHelp } from '../help/WelcomeHelp';
import { isWorkflowDoc } from '../../shared/workflow';
import { ExplorerSeparatorButton } from './ExplorerSeparatorButton';
import { LayoutModel } from './LayoutModel';
import { canvasTab } from './tabs/CanvasTab';
import { detailsTab } from './tabs/DetailsTab';
import { tabForId } from './tabs/allTabs';
import { LayoutPanel } from './LayoutPanel';

// Fallback "item" shown when the tree selection isn't a document/repo/split.
const CONFIG_ITEM_ID = 'config';

export const ProjectLayout = ({
  project,
  treeCollapsed,
  resetSignal,
  chatSignal,
}: {
  project: ProjectObj,
  treeCollapsed: boolean,
  resetSignal: number,
  chatSignal: number,
}) => {
  const styleReady = useFlexlayoutTheme();
  const dark = useTheme().palette.mode === 'dark';
  const [activeShowItemId, setActiveShowItemId] = useState<string | undefined>(undefined);
  const setEditedDoc = useProjectStore(state => state.setEditedDoc);
  const setTreeCollapsed = useExplorerPanelStore(state => state.setTreeCollapsed);
  const navigate = useNavigate();
  // Documents whose canvas the user closed, so it is not opened again on its own.
  const closedCanvases = useRef<Set<string>>(new Set());

  const [layout, setLayout] = useState(() => LayoutModel.create(!treeCollapsed));
  const chatLayout = useChatLayout(layout, project.name);
  const [layoutRoot, setLayoutRoot] = useState<HTMLElement | null>(null);

  const activeDocId = activeShowItemId ? idFromDocId(activeShowItemId) : undefined;
  const activeDoc = activeDocId
    ? project.allDocuments.find(d => d.docid === activeDocId)
    : undefined;
  const previewAvailable = activeDoc ? hasPreview(activeDoc.data) : false;

  // When the reset button in the header is pressed, rebuild the layout in its
  // original left/right arrangement while keeping the currently open details tabs.
  useEffect(() => {
    if (resetSignal === 0) return;
    setLayout(layout.resetKeepingDetails(!treeCollapsed, activeShowItemId));
  }, [resetSignal]);

  // The chat button in the header selects the last chat tab used, or opens a new one.
  useEffect(() => {
    if (chatSignal === 0) return;
    chatLayout.openOrFocusChatTab();
  }, [chatSignal, chatLayout]);

  useEffect(() => {
    layout.setTreeVisible(!treeCollapsed);
  }, [treeCollapsed, layout]);

  // The tree owns the selection; when it changes, open or focus that item's details tab.
  const handleSelectItem = useCallback((rawShowItemId: string | undefined) => {
    if (!rawShowItemId) return;

    const kind = classifyItemId(rawShowItemId);
    if (kind === ItemKind.Chat) {
      chatLayout.openOrSelectChatTab(rawShowItemId);
      return;
    }
    // Toolkit / split groups no longer open a tab; their info shows in a hover tooltip.
    if (kind === ItemKind.Split) return;

    let showItemId = rawShowItemId;
    if (kind === ItemKind.Config) showItemId = CONFIG_ITEM_ID;

    // Picking the item in the tree asks for its canvas again.
    const pickedDocId = idFromDocId(showItemId);
    if (pickedDocId) {
      closedCanvases.current.delete(pickedDocId);
    }
    layout.openOrFocusDetailsTab(showItemId, project);
    setActiveShowItemId(showItemId);
  }, [layout, chatLayout, project]);

  // A show request from outside the tree opens that document's tab; a request from before mount is skipped.
  const showRequest = useShowDocumentStore(state => state.request);
  const handledShowSeq = useRef(useShowDocumentStore.getState().request?.seq ?? 0);
  useEffect(() => {
    if (!showRequest || showRequest.seq === handledShowSeq.current) return;
    handledShowSeq.current = showRequest.seq;
    if (!project.documentIds.has(showRequest.docOid)) return;
    handleSelectItem(idDocId(showRequest.docOid));
  }, [showRequest, handleSelectItem, project]);

  // Follows the document, not the selection: a new workflow is selected before it
  // loads. Keyed on the docid, not the document object, which is rebuilt on every
  // render and would reopen a canvas the user just closed.
  const canvasDocId = activeDoc && isWorkflowDoc(activeDoc.data) ? activeDoc.docid : undefined;
  const canvasDocName = activeDoc?.name;
  useEffect(() => {
    if (canvasDocId && !closedCanvases.current.has(canvasDocId)) {
      layout.openOrFocusCanvasTab(canvasDocId, canvasDocName ?? '');
    }
  }, [canvasDocId, canvasDocName, layout]);

  useEffect(() => {
    if (previewAvailable && activeDocId) {
      layout.setPreview(activeDocId, activeDoc!.name);
    } else {
      layout.setPreview();
    }
  }, [activeShowItemId, previewAvailable, activeDocId, layout]);

  // A started run opens (or focuses) its output tab. Keyed on the run token, so a
  // re-run brings the tab back after it was closed, while live chunk updates don't.
  const runs = useWorkflowRunStore(state => state.runs);
  const shownTokens = useRef<{ [workflowName: string]: string }>({});
  useEffect(() => {
    for (const [workflowName, run] of Object.entries(runs)) {
      if (shownTokens.current[workflowName] === run.token) continue;
      shownTokens.current[workflowName] = run.token;
      layout.openOrFocusOutputTab(workflowName);
    }
  }, [runs, layout]);

  // Keep open tabs in sync with the project: close tabs whose document was
  // deleted, then rename the survivors (e.g. a new notebook's tab once its
  // document loads).
  useEffect(() => {
    layout.closeMissingDocuments(project);
    layout.syncTabNames(project);
  }, [project, layout]);

  const handleAction = useCallback((action: Action) => {
    // Closing the last tab of a document drops its edits, after the dispatch.
    if (action.type === Actions.DELETE_TAB) {
      const tabId = action.data.node as string;
      tabForId(tabId)?.onClosed(tabId);
      const docid = layout.docIdOfTab(tabId);
      if (docid) {
        if (detailsTab.owns(tabId) || canvasTab.owns(tabId)) {
          closedCanvases.current.add(docid);
        }
        queueMicrotask(() => {
          // The canvas belongs to the document's details tab, so it closes with it,
          // and the URL moves to whichever details tab is left.
          if (detailsTab.owns(tabId)) {
            layout.closeCanvasTab(docid);
            const nextTab = layout.activeDetailsTab();
            setActiveShowItemId(nextTab?.getConfig()?.showItemId);
            navigate(projectPath(project.name, nextTab && layout.docIdOfTab(nextTab.getId())), { replace: true });
          }
          if (!layout.hasOtherTabForDoc(docid, tabId)) {
            setEditedDoc(docid, null);
          }
        });
      }
    }
    if (action.type === Actions.SELECT_TAB) {
      const tabId = action.data.tabNode as string;
      if (tabId) {
        tabForId(tabId)?.onSelected(tabId);
      }
      if (tabId && detailsTab.owns(tabId)) {
        const node = layout.getTab(tabId);
        if (node) {
          setActiveShowItemId(node.getConfig()?.showItemId);
        }
      }
    }
    return action;
  }, [layout, setEditedDoc, navigate, project.name]);

  // A splitter drag can open or shut the tree panel, so the folded state follows it.
  const handleModelChange = useCallback((_model: Model, action: Action) => {
    if (action.type === Actions.ADJUST_WEIGHTS) {
      setTreeCollapsed(!layout.isTreeVisible());
    }
  }, [layout, setTreeCollapsed]);

  // A middle click closes the tab, with the same cleanup as its X button.
  const handleAuxMouseClick = useCallback<NodeMouseEvent>((node, event) => {
    if (event.button !== 1 || !(node instanceof TabNode) || !node.isCloseable()) return;
    // In the rename box a middle click pastes text on Linux.
    if (event.target instanceof HTMLInputElement) return;
    layout.model.doAction(handleAction(Actions.deleteTab(node.getId())));
  }, [layout, handleAction]);

  const onRenderTab = useCallback((node: TabNode, renderValues: ITabRenderValues) => {
    const showItemId = node.getConfig()?.showItemId as string | undefined;
    if (!showItemId) return;
    const kind = classifyTab(showItemId, project);
    if (!kind) return;
    const style = TAB_KIND_STYLES[kind];
    const Icon = style.icon;
    renderValues.leading = <Icon sx={{ fontSize: 16, color: dark ? style.darkColor : style.color }} />;
  }, [project.allDocuments, dark]);

  const factory = (node: TabNode) => (
    <LayoutPanel
      component={node.getComponent()}
      config={node.getConfig()}
      project={project}
      onSelectItem={handleSelectItem}
    />
  );

  // Shown by flexlayout in a panel with no tabs.
  const renderPlaceHolder = () => {
    if (project.name === DEFAULT_PROJECT) {
      return <WelcomeHelp />;
    }
    return (
      <ProjectHelp
        onNewChat={() => chatLayout.openNewChatTab()}
        onDocumentCreated={(oid) => {
          // The tree marks the document the URL names.
          navigate(projectPath(project.name, oid), { replace: true });
          handleSelectItem(idDocId(oid));
        }}
      />
    );
  };

  return (
    // Holds the layout's elements without a box of its own.
    <Box ref={setLayoutRoot} sx={{ display: 'contents' }}>
      {styleReady && (
        <Layout
          model={layout.model}
          factory={factory}
          onRenderTab={onRenderTab}
          onTabSetPlaceHolder={renderPlaceHolder}
          onAction={handleAction}
          onModelChange={handleModelChange}
          onAuxMouseClick={handleAuxMouseClick}
          // Panels resize when the splitter is let go, not while it is dragged.
          realtimeResize={false}
        />
      )}
      {!styleReady && <Box data-testid="layout-placeholder" sx={{ position: 'absolute', inset: 0 }} />}
      <ExplorerSeparatorButton layout={layout} root={layoutRoot} />
    </Box>
  );
};
